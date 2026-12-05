"""Frozen design-gate, reachability, mutation, and hygiene tests for Wave 25 X-A1b34."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import verdict as v

ROOT = Path(__file__).resolve().parent
BANNED = chr(111) + chr(114) + chr(120)


def _load_gate() -> dict:
    raw = (ROOT / "design_gate.json").read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259: {c}")))


def test_gate_rfc8259_and_pinned_digests():
    gate = _load_gate()
    assert gate["schema_version"] == "wave25-xa1b-audit-gate-v1"
    assert gate["compute_policy"]["remote_usd_cap"] == 0
    assert gate["compute_policy"]["tracked_runs_planned"] == 0
    pins = gate["target_artifacts_sha256"]
    for key in (
        "src/heat_kernel_dh.py",
        "src/beta_amplitude_map.py",
        "src/dh_crosscheck.py",
        "results/beta_g2_handoff.json",
        "report.md",
        "reproduce.py",
    ):
        assert len(pins[key]) == 64


def test_all_four_verdicts_reachable():
    gate = _load_gate()
    witnesses = gate["verdict_rules"]["reachability_witnesses"]
    seen = set()
    for expected, grades in witnesses.items():
        res = v.reduce_verdict(grades)
        assert res["overall_verdict"] == expected
        assert res["link1_full_pass_granted"] is False
        seen.add(expected)
    assert seen == set(v.OVERALL_VERDICTS)


def test_single_probe_grade_flip_mutations():
    base = {p: "VERIFIED_PASS" for p in v.REQUIRED_PROBES}
    assert v.reduce_verdict(base)["overall_verdict"] == "AUDIT_VERIFIED_PASS"
    for p in v.REQUIRED_PROBES:
        m_corr = copy.deepcopy(base)
        m_corr[p] = "PASS_WITH_CORRECTIONS"
        assert v.reduce_verdict(m_corr)["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"
        m_open = copy.deepcopy(base)
        m_open[p] = "OPEN"
        assert v.reduce_verdict(m_open)["overall_verdict"] == "AUDIT_INCOMPLETE"
        m_fail = copy.deepcopy(base)
        m_fail[p] = "FAIL"
        assert v.reduce_verdict(m_fail)["overall_verdict"] == "AUDIT_FAIL"


def test_per_probe_graders_reachable_and_sensitive():
    assert v.grade_p1_provenance(True, True, True, 0) == "VERIFIED_PASS"
    assert v.grade_p1_provenance(True, True, True, 1) == "PASS_WITH_CORRECTIONS"
    assert v.grade_p1_provenance(False, True, True, 0) == "FAIL"

    assert v.grade_p2_heat_kernel(True, True, True, True, True, 0) == "VERIFIED_PASS"
    assert v.grade_p2_heat_kernel(True, True, True, False, True, 0) == "OPEN"
    assert v.grade_p2_heat_kernel(True, True, True, True, True, 1) == "PASS_WITH_CORRECTIONS"
    assert v.grade_p2_heat_kernel(False, True, True, True, True, 0) == "FAIL"

    assert v.grade_p3_beta_map(True, True, True, True, True, 0) == "VERIFIED_PASS"
    assert v.grade_p3_beta_map(True, True, True, False, True, 0) == "PASS_WITH_CORRECTIONS"
    assert v.grade_p3_beta_map(True, True, False, True, True, 0) == "FAIL"

    assert v.grade_p4_handoff(True, True, True, 0) == "VERIFIED_PASS"
    assert v.grade_p4_handoff(True, True, False, 0) == "PASS_WITH_CORRECTIONS"
    assert v.grade_p4_handoff(True, False, True, 0) == "FAIL"

    assert v.grade_p5_lean(True, True, True, 15, 4) == "VERIFIED_PASS"
    assert v.grade_p5_lean(True, True, True, 14, 4) == "OPEN"
    assert v.grade_p5_lean(True, True, True, 15, 3) == "OPEN"
    assert v.grade_p5_lean(True, False, True, 15, 4) == "FAIL"


def test_invalid_grades_rejected():
    with pytest.raises(ValueError):
        v.reduce_verdict({"P1": "PASS", "P2": "VERIFIED_PASS", "P3": "VERIFIED_PASS", "P4": "VERIFIED_PASS", "P5": "VERIFIED_PASS"})
    with pytest.raises(ValueError):
        v.reduce_verdict({"P1": "VERIFIED_PASS"})


def test_decisions_tsv_no_duplicates():
    lines = [ln for ln in (ROOT / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) >= 2
    ids = [ln.split("\t")[0] for ln in lines[1:]]
    assert len(ids) == len(set(ids))


def test_hygiene_no_banned_token_or_control_bytes():
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts or path.suffix.lower() in (".png", ".pdf"):
            continue
        raw = path.read_bytes()
        for b in raw:
            assert b not in range(0x00, 0x20) or b in (0x09, 0x0A, 0x0D), f"Control byte {b:#x} in {path}"
            assert b != 0x7F, f"DEL byte in {path}"
        text = raw.decode("utf-8").lower()
        assert BANNED not in text, f"Banned token in {path}"
