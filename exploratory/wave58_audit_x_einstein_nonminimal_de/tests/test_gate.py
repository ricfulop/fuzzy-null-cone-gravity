"""Task-0 frozen gate tests for Wave 58 Track 1A independent audit."""

import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("wave58_x_einstein_frozen_gate", ROOT / "verdict.py")
GATE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(GATE)


def clean_evidence(tmp_root=None):
    hashes = {}
    for rel in GATE.DESIGN["result_files"]:
        if tmp_root is not None:
            p = tmp_root / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("{}\n")
            hashes[rel] = GATE.file_sha256(p)
        else:
            hashes[rel] = "0" * 64
    return {
        "schema_version": 1,
        "audit_lean_version": "4.36.0",
        "results_sha256": hashes,
        "custody": dict.fromkeys(GATE.DESIGN["custody_keys"], "pass"),
        "verification": dict.fromkeys(GATE.DESIGN["verification_keys"], "pass"),
        "decisive": dict.fromkeys(GATE.DESIGN["decisive_keys"], "clear"),
        "counterfactuals": dict.fromkeys(
            GATE.DESIGN["counterfactual_keys"], "EINSTEIN_NONMINIMAL_DE_OBSTRUCTED"
        ),
        "flags": {
            "verifier_hardening_gap": False,
            "scope_amendment_required": False,
        },
        "counts": {
            "target_pytest_passed": 40,
            "tamper_fixtures_total": 25,
            "tamper_verdict_rejected": 25,
            "tamper_verdict_accepted": 0,
            "tamper_boundary_rejected": 25,
            "tamper_boundary_accepted": 0,
            "target_lean_theorems": 24,
            "target_lean_mutations_killed": 24,
            "audit_lean_theorems": 24,
            "audit_lean_mutations_killed": 24,
            "audit_lean_axioms": 0,
            "audit_lean_imports": 0,
            "audit_lean_sorry": 0,
            "audit_lean_warnings": 0,
            "gigalean_pins_checked": 5,
            "gigalean_pins_verified": 5,
            "gigalean_vbm_writes": 0,
            "figures_rendered": 2,
            "s3_commuting_pairs_checked": 18,
            "s3_tau_points_checked": 3,
            "s3_modular_dps": 80,
            "paid_usd": 0,
            "remote_launches": 0,
        },
    }


def test_verified_branch(tmp_path):
    e = clean_evidence(tmp_path)
    assert GATE.classify(e) == "VERIFIED"
    assert GATE.classify(e, root=tmp_path) == "VERIFIED"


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
    e3["verification"]["probe2_expanded_stress_tests"] = "unresolved"
    assert GATE.classify(e3) == "AMENDED"

    e4 = clean_evidence()
    e4["decisive"]["lean_or_pin_contradiction"] = "unresolved"
    assert GATE.classify(e4) == "AMENDED"


@pytest.mark.parametrize(
    "key",
    [
        "fresh_replay_failure",
        "jordan_likelihood_contradiction",
        "s3_orbifold_contradiction",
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
    e["counterfactuals"][cf_key] = "EINSTEIN_NONMINIMAL_DE_VIABLE_UNSCREENED"
    e["decisive"]["counterfactual_verdict_flip"] = "witness"
    assert GATE.classify(e) == "REFUTED"


def test_counterfactual_inconsistency_fails_closed():
    e1 = clean_evidence()
    e1["counterfactuals"]["F123"] = "EINSTEIN_NONMINIMAL_DE_VIABLE_SCREENED_ONLY"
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
        ("paid_usd", 1),
        ("remote_launches", 1),
        ("audit_lean_theorems", 23),
        ("audit_lean_mutations_killed", 23),
        ("target_pytest_passed", 39),
        ("tamper_fixtures_total", 24),
        ("s3_commuting_pairs_checked", 17),
        ("s3_tau_points_checked", 2),
        ("s3_modular_dps", 79),
        ("figures_rendered", 1),
        ("gigalean_pins_verified", 4),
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


def test_fake_lean_version_never_leaks():
    e = clean_evidence()
    e["audit_lean_version"] = "4.35.0"
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"
    e["flags"]["scope_amendment_required"] = True
    assert GATE.classify(e) == "INVALID_FAIL_CLOSED"


def test_disk_hash_tamper_fails_closed(tmp_path):
    e = clean_evidence(tmp_path)
    (tmp_path / "results/probe3_s3_orbifold.json").write_text('{"tampered": true}\n')
    assert GATE.classify(e, root=tmp_path) == "INVALID_FAIL_CLOSED"


def test_schema_type_and_tamper_hardening():
    for bad_version in (0, 2, True, 1.0, "1"):
        e = clean_evidence()
        e["schema_version"] = bad_version
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"

    for section in (
        None,
        "results_sha256",
        "custody",
        "verification",
        "decisive",
        "counterfactuals",
        "flags",
        "counts",
    ):
        e = clean_evidence()
        target = e if section is None else e[section]
        target["injected_extra"] = True
        assert GATE.classify(e) == "INVALID_FAIL_CLOSED"

    e_gap = clean_evidence()
    e_gap["counts"]["tamper_verdict_rejected"] = 24
    e_gap["counts"]["tamper_verdict_accepted"] = 1
    assert GATE.classify(e_gap) == "INVALID_FAIL_CLOSED"

    e_bgap = clean_evidence()
    e_bgap["counts"]["tamper_boundary_rejected"] = 24
    e_bgap["counts"]["tamper_boundary_accepted"] = 1
    assert GATE.classify(e_bgap) == "INVALID_FAIL_CLOSED"

    for field in ("audit_lean_axioms", "paid_usd", "remote_launches", "gigalean_vbm_writes"):
        e_bool = clean_evidence()
        e_bool["counts"][field] = False
        assert GATE.classify(e_bool) == "INVALID_FAIL_CLOSED"
        e_float = clean_evidence()
        e_float["counts"][field] = 0.0
        assert GATE.classify(e_float) == "INVALID_FAIL_CLOSED"

    e_flag = clean_evidence()
    e_flag["flags"]["verifier_hardening_gap"] = 0
    assert GATE.classify(e_flag) == "INVALID_FAIL_CLOSED"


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
    assert GATE.read_verdict(bad, root=tmp_path) == "INVALID_FAIL_CLOSED"
    proc = subprocess.run(
        [sys.executable, "-B", str(ROOT / "verdict.py"), str(bad), "--root", str(tmp_path)],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 1
    assert proc.stdout.strip() == "INVALID_FAIL_CLOSED"


def test_cli_verified_exit_zero(tmp_path):
    good = tmp_path / "good.json"
    good.write_text(json.dumps(clean_evidence(tmp_path)))
    proc = subprocess.run(
        [sys.executable, "-B", str(ROOT / "verdict.py"), str(good), "--root", str(tmp_path)],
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
