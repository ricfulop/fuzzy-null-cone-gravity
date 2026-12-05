"""Frozen Task 0 gate and verdict unit tests for X-A3b-G0cG1."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE))
import verdict as vd


def _strict_load(path: Path) -> dict:
    def reject_const(val: str) -> None:
        raise ValueError(f"non-RFC8259 constant: {val}")

    def reject_dup(pairs: list[tuple[str, object]]) -> dict:
        out: dict = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"duplicate key: {k}")
            out[k] = v
        return out

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=reject_const,
        object_pairs_hook=reject_dup,
    )


def _base_payload() -> dict:
    return {
        "probes": {pid: {"passed": True} for pid in vd.REQUIRED_PROBES},
        "lean_theorems": 22,
        "lean_mutations_killed": 7,
        "lean_mutations_total": 7,
        "lean_warnings": 0,
        "lean_sorry": 0,
        "findings": [],
        "link1_pass_claimed": False,
    }


def test_gate_json_strict_and_pins() -> None:
    gate = _strict_load(HERE / "design_gate.json")
    assert gate["audit_id"] == "X-A3b-G0cG1"
    assert gate["cross_family"] is True
    assert gate["target_commit"] == "c7a81a8ab0dfaf6e4aad6a9f2c211b6c668b157b"
    assert len(gate["pinned_target_files"]) == 34
    for rel, info in gate["pinned_target_files"].items():
        assert len(info["sha256"]) == 64, rel
        assert info["bytes"] > 0, rel


def test_verdict_all_four_outcomes() -> None:
    gate = _strict_load(HERE / "design_gate.json")
    p = _base_payload()
    r = vd.evaluate_audit(p, gate)
    assert r["verdict"] == "AUDIT_CONFIRMED"
    assert r["g0c_global_symbolic_certificate"] == "CERTIFIED"
    assert r["g1_structure_certificate"] == "CERTIFIED"

    p_min = _base_payload()
    p_min["findings"] = [{"id": "G1-m1", "severity": "MINOR"}]
    assert vd.evaluate_audit(p_min, gate)["verdict"] == "AUDIT_CONFIRMED_WITH_MINOR_NOTES"

    p_maj = _base_payload()
    p_maj["findings"] = [{"id": "G0C-M1", "severity": "MAJOR"}]
    r_maj = vd.evaluate_audit(p_maj, gate)
    assert r_maj["verdict"] == "AUDIT_AMENDED_MAJOR"
    assert r_maj["mathematical_truth_status"] == "CONFIRMED"

    p_crit = _base_payload()
    p_crit["findings"] = [{"id": "G0C-C1", "severity": "CRITICAL"}]
    r_crit = vd.evaluate_audit(p_crit, gate)
    assert r_crit["verdict"] == "AUDIT_REFUTED_CRITICAL"
    assert r_crit["mathematical_truth_status"] == "REFUTED"


def test_verdict_fail_closed_guards() -> None:
    gate = _strict_load(HERE / "design_gate.json")

    p_fail_probe = _base_payload()
    p_fail_probe["probes"]["P2"]["passed"] = False
    r = vd.evaluate_audit(p_fail_probe, gate)
    assert r["verdict"] == "AUDIT_REFUTED_CRITICAL"
    assert r["g0c_global_symbolic_certificate"] == "UNVERIFIED"

    p_bad_bool = _base_payload()
    p_bad_bool["probes"]["P1"]["passed"] = 1
    with pytest.raises(ValueError):
        vd.evaluate_audit(p_bad_bool, gate)

    p_bad_lean = _base_payload()
    p_bad_lean["lean_theorems"] = 19
    with pytest.raises(ValueError):
        vd.evaluate_audit(p_bad_lean, gate)

    p_link1 = _base_payload()
    p_link1["link1_pass_claimed"] = True
    with pytest.raises(ValueError):
        vd.evaluate_audit(p_link1, gate)
