"""Frozen design-gate, reachability, mutation, and hygiene tests for Wave 25 X-A1/A3a."""
from __future__ import annotations

import copy
import csv
import json
import subprocess
from pathlib import Path

import pytest

import verdict as v

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
DECISIONS_PATH = HERE / "decisions.tsv"
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).lower()


def _strict_load_json(path: Path):
    def _reject_constants(val: str):
        raise ValueError(f"Non-RFC-8259 JSON constant encountered: {val!r}")

    text = path.read_text(encoding="utf-8")
    return json.loads(text, parse_constant=_reject_constants)


def test_design_gate_strict_rfc8259_and_schema():
    gate = _strict_load_json(GATE_PATH)
    assert gate["frozen"] is True
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert set(gate["audit_tasks"].keys()) == set(v.REQUIRED_TASKS)
    assert set(gate["verdict_classes"]) == set(v.VALID_OVERALL_VERDICTS)
    assert gate["compute_and_hygiene_limits"]["remote_spend_usd"] == 0
    assert gate["compute_and_hygiene_limits"]["no_git_push_or_pr"] is True


def test_all_verdict_classes_reachable_from_frozen_controls():
    gate = _strict_load_json(GATE_PATH)
    controls = gate["reachability_synthetic_controls"]
    assert set(controls.keys()) == set(v.VALID_OVERALL_VERDICTS)
    for expected_verdict, payload in controls.items():
        res = v.evaluate_gate_payload(payload)
        assert res["overall_verdict"] == expected_verdict


def test_single_grade_mutations_flip_verdict():
    gate = _strict_load_json(GATE_PATH)
    base_pass = copy.deepcopy(
        gate["reachability_synthetic_controls"]["AUDIT_VERIFIED_PASS"]
    )
    assert v.evaluate_gate_payload(base_pass)["overall_verdict"] == "AUDIT_VERIFIED_PASS"

    # Mutating any single task from VERIFIED_PASS flips overall verdict deterministically.
    for task in v.REQUIRED_TASKS:
        m_corr = copy.deepcopy(base_pass)
        m_corr["task_grades"][task] = "VERIFIED_WITH_CORRECTIONS"
        assert (
            v.evaluate_gate_payload(m_corr)["overall_verdict"]
            == "AUDIT_VERIFIED_WITH_CORRECTIONS"
        )

        m_open = copy.deepcopy(base_pass)
        m_open["task_grades"][task] = "OPEN"
        assert (
            v.evaluate_gate_payload(m_open)["overall_verdict"]
            == "AUDIT_INCOMPLETE"
        )

        m_fail = copy.deepcopy(base_pass)
        m_fail["task_grades"][task] = "FAIL"
        assert (
            v.evaluate_gate_payload(m_fail)["overall_verdict"]
            == "AUDIT_FAIL"
        )

    # Mutating severity counts alone also flips overall verdict.
    m_maj = copy.deepcopy(base_pass)
    m_maj["major_findings_count"] = 1
    assert (
        v.evaluate_gate_payload(m_maj)["overall_verdict"]
        == "AUDIT_VERIFIED_WITH_CORRECTIONS"
    )
    m_crit = copy.deepcopy(base_pass)
    m_crit["critical_findings_count"] = 1
    assert v.evaluate_gate_payload(m_crit)["overall_verdict"] == "AUDIT_FAIL"


def test_invalid_inputs_rejected():
    gate = _strict_load_json(GATE_PATH)
    bad_grade = copy.deepcopy(
        gate["reachability_synthetic_controls"]["AUDIT_VERIFIED_PASS"]
    )
    bad_grade["task_grades"][v.REQUIRED_TASKS[0]] = "BOGUS"
    with pytest.raises(ValueError):
        v.evaluate_gate_payload(bad_grade)

    missing_task = copy.deepcopy(
        gate["reachability_synthetic_controls"]["AUDIT_VERIFIED_PASS"]
    )
    del missing_task["task_grades"][v.REQUIRED_TASKS[0]]
    with pytest.raises(ValueError):
        v.evaluate_gate_payload(missing_task)

    neg_count = copy.deepcopy(
        gate["reachability_synthetic_controls"]["AUDIT_VERIFIED_PASS"]
    )
    neg_count["critical_findings_count"] = -1
    with pytest.raises(ValueError):
        v.evaluate_gate_payload(neg_count)


def test_decisions_tsv_no_duplicates():
    with DECISIONS_PATH.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) >= 5
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids)), f"Duplicate decision IDs: {ids}"
    tuples = [tuple(r.values()) for r in rows]
    assert len(tuples) == len(set(tuples)), "Duplicate rows in decisions.tsv"


def test_hygiene_no_control_bytes_or_banned_token():
    for path in sorted(HERE.rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        assert BANNED_TOKEN not in path.name.lower(), f"Banned token in filename {path.name}"
        if path.suffix.lower() in {".png", ".pdf"}:
            continue
        raw = path.read_bytes()
        for idx, b in enumerate(raw):
            if (b < 0x20 and b not in (0x09, 0x0A, 0x0D)) or b == 0x7F:
                pytest.fail(f"Control byte 0x{b:02x} at offset {idx} in {path.name}")
        text = raw.decode("utf-8")
        assert BANNED_TOKEN not in text.lower(), f"Banned token in {path.name}"


def test_quarantine_non_ancestry_head_and_targets():
    gate = _strict_load_json(GATE_PATH)
    targets = ["HEAD"]
    for builder in gate["audited_builders"]:
        targets.extend(builder["pinned_commits"].values())
    for forbidden in gate["quarantine_forbidden_ancestors"]:
        for target in targets:
            res = subprocess.run(
                ["git", "merge-base", "--is-ancestor", forbidden, target],
                cwd=HERE,
                capture_output=True,
                check=False,
            )
            assert res.returncode == 1, (
                f"Quarantine violation or missing ref: {forbidden} vs {target} "
                f"(rc={res.returncode}, stderr={res.stderr.decode()})"
            )
