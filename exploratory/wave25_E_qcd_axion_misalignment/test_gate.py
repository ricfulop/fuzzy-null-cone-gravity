from __future__ import annotations

import json
from pathlib import Path

import pytest

from gate_contract import DEFAULT_GATE, load_frozen_gate, parse_strict_json
from verdict import classify_point


def in_scope_point(**overrides):
    point = {
        "f_a_GeV": 1e12,
        "f_I_GeV": 1e12,
        "H_I_GeV": 1e6,
        "D": 2.0,
        "n_II": 1,
        "uncorrelated": True,
        "full_dm": True,
        "pq_broken": True,
        "standard_history": True,
    }
    point.update(overrides)
    return point


def test_gate_is_frozen_and_strict_json():
    gate = load_frozen_gate()
    assert gate["status"] == "FROZEN_BEFORE_SWEEP"
    assert gate["scan"]["output_rows_expected"] == 564
    assert parse_strict_json(DEFAULT_GATE.read_bytes()) == gate


def test_gate_tamper_is_rejected(tmp_path: Path):
    raw = DEFAULT_GATE.read_bytes().replace(b"FROZEN_BEFORE_SWEEP", b"TAMPERED_BEFORE_SWEEP")
    path = tmp_path / "design_gate.json"
    path.write_bytes(raw)
    with pytest.raises(ValueError, match="hash mismatch"):
        load_frozen_gate(path)


def test_nonstandard_json_constant_is_rejected():
    with pytest.raises(ValueError, match="non-RFC JSON constant"):
        parse_strict_json(b'{"x": NaN}')


def test_duplicate_json_object_keys_are_rejected():
    with pytest.raises(ValueError, match="duplicate JSON object key"):
        parse_strict_json(b'{"x": 1, "x": 2}')


def test_all_frozen_verdict_classes_are_reachable():
    gate = load_frozen_gate()
    outcomes = {
        classify_point(in_scope_point(H_I_GeV=1e6), gate)["verdict"],
        classify_point(in_scope_point(H_I_GeV=1e8), gate)["verdict"],
        classify_point(in_scope_point(H_I_GeV=1e13), gate)["verdict"],
        classify_point({"f_a_GeV": 1e12}, gate)["verdict"],
        classify_point(in_scope_point(H_I_GeV=-1), gate)["verdict"],
    }
    assert outcomes == {
        "CONDITIONAL_SURVIVES",
        "EXCLUDED_BY_CDI",
        "PQ_RESTORED",
        "UNDETERMINED",
        "INVALID",
    }


def test_scope_and_strict_threshold_boundaries():
    gate = load_frozen_gate()
    ref = in_scope_point()
    f_i = ref["f_I_GeV"]
    d = ref["D"]
    beta = gate["fixed_inputs"]["beta_iso_max"]
    a_s = gate["fixed_inputs"]["A_s"]
    h_at_beta = 2.0 * 3.141592653589793 * f_i / d * (a_s * beta / (1.0 - beta)) ** 0.5
    result = classify_point(in_scope_point(H_I_GeV=h_at_beta), gate)
    assert result["verdict"] == "UNDETERMINED"
    assert result["reason"] == "STRICT_BOUNDARY_CONTACT"
    assert result["beta_iso"] == pytest.approx(beta, rel=1e-12)
    assert classify_point(in_scope_point(H_I_GeV=h_at_beta * (1.0 - 1e-8)), gate)["verdict"] == "CONDITIONAL_SURVIVES"
    assert classify_point(in_scope_point(H_I_GeV=h_at_beta * (1.0 + 1e-8)), gate)["verdict"] == "EXCLUDED_BY_CDI"
    assert classify_point(in_scope_point(n_II=1.0), gate)["verdict"] == "CONDITIONAL_SURVIVES"
    assert classify_point(in_scope_point(n_II=True), gate)["verdict"] == "INVALID"
    assert classify_point(in_scope_point(n_II=1.5), gate)["verdict"] == "UNDETERMINED"
    assert classify_point(in_scope_point(H_I_GeV=2.0 * 3.141592653589793 * f_i), gate)["verdict"] == "PQ_RESTORED"
    assert classify_point(in_scope_point(n_II=2), gate)["verdict"] == "UNDETERMINED"

