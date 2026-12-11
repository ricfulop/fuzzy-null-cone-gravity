"""Immutable positive, negative, and hostile fixtures for the audit gate."""
import hashlib
import importlib.util
from pathlib import Path
import shutil

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("frozen_b2_audit_gate", ROOT / "verdict.py")
gate = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(gate)


@pytest.fixture
def case(tmp_path):
    shutil.copyfile(ROOT / "design_gate.json", tmp_path / "design_gate.json")
    digests = {}
    for name in gate.parse((ROOT / "design_gate.json").read_bytes())["sources"]:
        path = tmp_path / name
        path.parent.mkdir(exist_ok=True)
        path.write_text("{}")
        digests[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    metrics = dict(
        target_tests=9, target_check=True, fixtures=20, accepted_forgery=0,
        e1_rebuilt=True, e2_rebuilt=True, clock_headline_rel=3e-7,
        clock_headline_matches=True, clock_boundary_rel=3e-7,
        coupling_identity=True, quadrature_error=0.0, scalar_shift_obstructed=True,
        angular_wall=False, target_theorems=30, target_killed=30, new_theorems=20,
        new_killed=20, zero_axioms=True, pins=4, pin_declarations=111, vbm_writes=0,
        figures=2, counterfactuals=5,
    )
    return {"metrics": metrics, "sha256": digests}, tmp_path


@pytest.mark.parametrize("changes,expected", [
    ({}, "VERIFIED"), ({"accepted_forgery": 1}, "AMENDED"),
    ({"clock_boundary_rel": 0.1}, "AMENDED"), ({"quadrature_error": 0.1}, "AMENDED"),
    ({"angular_wall": True}, "AMENDED"), ({"e1_rebuilt": False}, "REFUTED"),
    ({"clock_headline_matches": False}, "REFUTED"), ({"new_killed": 19}, "REFUTED"),
    ({"accepted_forgery": 1, "coupling_identity": False}, "REFUTED"),
    ({"target_tests": True}, "INVALID_FAIL_CLOSED"),
    ({"clock_headline_rel": False}, "INVALID_FAIL_CLOSED"),
    ({"clock_headline_rel": float("nan")}, "INVALID_FAIL_CLOSED"),
    ({"clock_headline_rel": float("inf")}, "INVALID_FAIL_CLOSED"),
    ({"clock_headline_rel": -0.1}, "INVALID_FAIL_CLOSED"),
    ({"clock_headline_rel": " 0.1"}, "INVALID_FAIL_CLOSED"),
    ({"clock_headline_rel": "0.1 "}, "INVALID_FAIL_CLOSED"),
    ({"fixtures": -1}, "INVALID_FAIL_CLOSED"), ({"fixtures": 20.0}, "INVALID_FAIL_CLOSED"),
    ({"fixtures": 19}, "INVALID_FAIL_CLOSED"), ({"unknown": {}}, "INVALID_FAIL_CLOSED"),
    ({"target_killed": 31}, "INVALID_FAIL_CLOSED"), ({"vbm_writes": 1}, "INVALID_FAIL_CLOSED"),
])
def test_metrics(case, changes, expected):
    bundle, root = case
    bundle["metrics"].update(changes)
    assert gate.evaluate(bundle, root) == expected


@pytest.mark.parametrize("payload", ['{"a":1,"a":2}', '{"a":{"b":1,"b":2}}', '{"a":Infinity}'])
def test_strict_json(payload):
    with pytest.raises(ValueError):
        gate.parse(payload)


def test_digest(case):
    bundle, root = case
    (root / "results/physics.json").write_text('{"tampered": true}')
    assert gate.evaluate(bundle, root) == "INVALID_FAIL_CLOSED"


def test_design_digest(case):
    bundle, root = case
    design = root / "design_gate.json"
    design.write_bytes(design.read_bytes() + b" ")
    assert gate.evaluate(bundle, root) == "INVALID_FAIL_CLOSED"
