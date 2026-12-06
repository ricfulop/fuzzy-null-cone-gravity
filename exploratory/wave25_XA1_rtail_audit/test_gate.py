"""Frozen design-gate, reachability, mutation, quarantine, and hygiene tests for Wave 25 X-A1-Rtail."""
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

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_constants)


def test_design_gate_strict_rfc8259_and_schema() -> None:
    gate = _strict_load_json(GATE_PATH)
    assert gate["frozen"] is True
    assert gate["base_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert set(gate["audit_tasks"].keys()) == set(v.REQUIRED_TASKS)
    assert set(gate["verdict_classes"]) == set(v.VALID_OVERALL_VERDICTS)
    assert gate["compute_and_hygiene_limits"]["remote_spend_usd"] == 0
    assert gate["compute_and_hygiene_limits"]["no_git_push_or_pr"] is True


def test_all_four_verdict_classes_reachable() -> None:
    gate = _strict_load_json(GATE_PATH)
    controls = gate["reachability_synthetic_controls"]
    assert set(controls.keys()) == set(v.VALID_OVERALL_VERDICTS)
    for expected, payload in controls.items():
        assert v.evaluate_gate_payload(payload)["overall_verdict"] == expected


def test_single_grade_and_severity_mutations_flip_verdict() -> None:
    gate = _strict_load_json(GATE_PATH)
    base = copy.deepcopy(gate["reachability_synthetic_controls"]["AUDIT_VERIFIED_PASS"])
    for task in v.REQUIRED_TASKS:
        m1 = copy.deepcopy(base)
        m1["task_grades"][task] = "VERIFIED_WITH_CORRECTIONS"
        assert v.evaluate_gate_payload(m1)["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

        m2 = copy.deepcopy(base)
        m2["task_grades"][task] = "OPEN"
        assert v.evaluate_gate_payload(m2)["overall_verdict"] == "AUDIT_INCOMPLETE"

        m3 = copy.deepcopy(base)
        m3["task_grades"][task] = "REFUTED"
        assert v.evaluate_gate_payload(m3)["overall_verdict"] == "AUDIT_REFUTED_CRITICAL"

    m_maj = copy.deepcopy(base)
    m_maj["major_findings_count"] = 1
    assert v.evaluate_gate_payload(m_maj)["overall_verdict"] == "AUDIT_VERIFIED_WITH_CORRECTIONS"

    m_crit = copy.deepcopy(base)
    m_crit["critical_findings_count"] = 1
    assert v.evaluate_gate_payload(m_crit)["overall_verdict"] == "AUDIT_REFUTED_CRITICAL"


def test_invalid_inputs_rejected() -> None:
    gate = _strict_load_json(GATE_PATH)
    base = copy.deepcopy(gate["reachability_synthetic_controls"]["AUDIT_VERIFIED_PASS"])

    bad_grade = copy.deepcopy(base)
    bad_grade["task_grades"][v.REQUIRED_TASKS[0]] = "BOGUS"
    with pytest.raises(ValueError):
        v.evaluate_gate_payload(bad_grade)

    bool_crit = copy.deepcopy(base)
    bool_crit["critical_findings_count"] = True
    with pytest.raises(ValueError):
        v.evaluate_gate_payload(bool_crit)

    neg_maj = copy.deepcopy(base)
    neg_maj["major_findings_count"] = -1
    with pytest.raises(ValueError):
        v.evaluate_gate_payload(neg_maj)


def test_decisions_tsv_no_duplicates() -> None:
    with DECISIONS_PATH.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) >= 5
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids))
    tuples = [tuple(r.values()) for r in rows]
    assert len(tuples) == len(set(tuples))


def test_hygiene_no_control_bytes_or_banned_token() -> None:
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


def test_quarantine_non_ancestry_and_cipher_chronology() -> None:
    gate = _strict_load_json(GATE_PATH)
    pins = gate["audited_builder"]["pinned_commits"]
    targets = ["HEAD"] + list(pins.values())
    for forbidden in gate["quarantine_forbidden_ancestors"]:
        for target in targets:
            res = subprocess.run(
                ["git", "merge-base", "--is-ancestor", forbidden, target],
                cwd=HERE,
                capture_output=True,
                check=False,
            )
            assert res.returncode == 1, f"Quarantine violation: {forbidden} vs {target}"
    # Verify cipher frozen-gate -> G0 -> G1 R_low -> G1 R_tail chronology chain
    chain = [pins["design_gate"], pins["g0_exact_algebra"], pins["g1_r_low"], pins["g1_r_tail_numerics"]]
    for anc, desc in zip(chain, chain[1:]):
        res = subprocess.run(
            ["git", "merge-base", "--is-ancestor", anc, desc],
            cwd=HERE,
            capture_output=True,
            check=False,
        )
        assert res.returncode == 0, f"Chronology broken: {anc} not ancestor of {desc}"
