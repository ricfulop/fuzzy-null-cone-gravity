"""Task 0 frozen gate & single-grade verdict reachability tests for X-U2-T1 (Errata 33 & 51)."""
from __future__ import annotations

import copy
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import pytest

from verdict import (
    REQUIRED_PROBES,
    compute_verdict,
    dump_strict_json,
    load_strict_json,
)

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent.parent
GATE_PATH = ROOT / "design_gate.json"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


@pytest.fixture(scope="session", autouse=True)
def _clean_pycache_after_session():
    yield
    for p in ROOT.rglob("__pycache__"):
        shutil.rmtree(p, ignore_errors=True)
    for p in ROOT.rglob("*.pyc"):
        p.unlink(missing_ok=True)


def _clean_lean_status() -> dict[str, Any]:
    return {
        "compiled_clean": True,
        "theorem_count": 20,
        "mutations_killed": 6,
        "mutations_total": 6,
        "warning_count": 0,
        "sorry_count": 0,
        "axioms_used": ["propext", "Quot.sound"],
    }


def _all_pass_grades() -> dict[str, str]:
    return {p: "VERIFIED_PASS" for p in REQUIRED_PROBES}


def test_design_gate_schema_hashes_and_hygiene():
    gate = load_strict_json(GATE_PATH)
    assert gate["cross_family"] is True
    assert gate["auditor_model_family"] != gate["target_model_family"]
    assert gate["deliverable_requirements"]["remote_spend_usd"] == 0
    assert gate["deliverable_requirements"]["tracked_runs"] == 0
    pins = gate["target"]["pinned_files_sha256"]
    assert len(pins) == 7
    sha_re = re.compile(r"^[0-9a-f]{64}$")
    for rel, digest in pins.items():
        assert sha_re.match(digest), f"Bad SHA-256 for {rel}: {digest}"

    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix in {".png", ".pdf", ".pyc"}:
            continue
        raw = path.read_bytes()
        for b in raw:
            assert b in (9, 10) or (32 <= b <= 126) or b >= 128, f"Control byte 0x{b:02x} in {path}"
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token in {path}"


def test_quarantine_commits_not_ancestors():
    if not (REPO_ROOT / ".git").exists():
        return
    gate = load_strict_json(GATE_PATH)
    for bad in gate["quarantined_commits_must_not_be_ancestors"]:
        rc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", bad, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
        ).returncode
        assert rc == 1, f"Quarantined commit {bad} is an ancestor of HEAD!"


def test_all_verdict_classes_reachable_by_single_grade_mutation():
    gate = load_strict_json(GATE_PATH)
    reached: set[str] = set()

    out_pass = compute_verdict(_all_pass_grades(), [], gate, _clean_lean_status())
    assert out_pass["verdict"] == "AUDIT_VERIFIED_PASS"
    reached.add(out_pass["verdict"])

    g_min = _all_pass_grades()
    g_min["U2_independent_symbolic_qft_and_helicity"] = "PASS_WITH_MINOR_NOTES"
    f_min = [{"finding_id": "M1", "probe": "U2_independent_symbolic_qft_and_helicity", "severity": "MINOR", "summary": "minor"}]
    out_min = compute_verdict(g_min, f_min, gate, _clean_lean_status())
    assert out_min["verdict"] == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    reached.add(out_min["verdict"])

    g_maj = _all_pass_grades()
    g_maj["U3_60digit_numerical_and_ward_verification"] = "AMENDED_MAJOR"
    f_maj = [{"finding_id": "J1", "probe": "U3_60digit_numerical_and_ward_verification", "severity": "MAJOR", "summary": "major"}]
    out_maj = compute_verdict(g_maj, f_maj, gate, _clean_lean_status())
    assert out_maj["verdict"] == "AUDIT_AMENDED_MAJOR"
    reached.add(out_maj["verdict"])

    g_crit = _all_pass_grades()
    g_crit["U4_implementation_and_mutation_audit"] = "BLOCKER_DEFECT"
    f_crit = [{"finding_id": "C1", "probe": "U4_implementation_and_mutation_audit", "severity": "CRITICAL", "summary": "critical"}]
    out_crit = compute_verdict(g_crit, f_crit, gate, _clean_lean_status())
    assert out_crit["verdict"] == "AUDIT_BLOCKED_CRITICAL"
    reached.add(out_crit["verdict"])

    g_inc = _all_pass_grades()
    g_inc["U5_lean_formal_verification"] = "PENDING"
    out_inc = compute_verdict(g_inc, [], gate, None)
    assert out_inc["verdict"] == "AUDIT_INCOMPLETE"
    reached.add(out_inc["verdict"])

    assert reached == set(gate["verdict_classes"])


def test_every_probe_single_grade_escalation_dominance():
    gate = load_strict_json(GATE_PATH)
    for probe in REQUIRED_PROBES:
        grades = _all_pass_grades()
        grades[probe] = "BLOCKER_DEFECT"
        findings = [{"finding_id": f"C-{probe}", "probe": probe, "severity": "CRITICAL", "summary": "blocker"}]
        res = compute_verdict(grades, findings, gate, _clean_lean_status())
        assert res["verdict"] == "AUDIT_BLOCKED_CRITICAL"


def test_consistency_and_fail_closed_rejections():
    gate = load_strict_json(GATE_PATH)
    with pytest.raises(ValueError, match="contradicts"):
        compute_verdict(
            _all_pass_grades(),
            [{"finding_id": "J1", "probe": "U1_provenance_hygiene_replay", "severity": "MAJOR", "summary": "hidden"}],
            gate,
            _clean_lean_status(),
        )
    for k, v in [
        ("theorem_count", 19),
        ("mutations_killed", 5),
        ("warning_count", 1),
        ("sorry_count", 1),
        ("compiled_clean", False),
        ("axioms_used", ["propext", "Lean.ofReduceBool"]),
        ("theorem_count", True),
    ]:
        bad = copy.deepcopy(_clean_lean_status())
        bad[k] = v
        with pytest.raises(ValueError):
            compute_verdict(_all_pass_grades(), [], gate, bad)
    with pytest.raises(ValueError):
        dump_strict_json({"x": float("inf")})
