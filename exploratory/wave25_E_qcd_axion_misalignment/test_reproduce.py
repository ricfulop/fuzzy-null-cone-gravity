from __future__ import annotations

import copy
import json
import math
import sys
import types
from pathlib import Path

import pytest

import reproduce
from gate_contract import FROZEN_GATE_SHA256, DEFAULT_GATE, load_frozen_gate, parse_strict_json
from reproduce import (
    abundance_response,
    build_handoff,
    check_fixed_configuration,
    check_environment_guards,
    finite_difference_response,
    omega_axion,
    omega_dm,
    solve_angle,
    verify_handoff,
)
from verdict import classify_point


ROOT = Path(__file__).parent


def _mock_local_platform(monkeypatch, cpu_idle_pct, memory_free_pct):
    monkeypatch.setattr(reproduce, "sys", types.SimpleNamespace(platform="darwin"))
    monkeypatch.setattr(
        reproduce,
        "_read_local_headroom",
        lambda: {"cpu_idle_pct": cpu_idle_pct, "memory_free_pct": memory_free_pct},
    )


def test_local_telemetry_parser_reads_cpu_idle_and_free_memory():
    result = reproduce._parse_local_headroom(
        "CPU usage: 47.87% user, 24.48% sys, 27.63% idle",
        "System-wide memory free percentage: 66%",
    )
    assert result == {"cpu_idle_pct": 27.63, "memory_free_pct": 66.0}


def test_local_headroom_reader_calls_the_required_macos_telemetry(monkeypatch):
    calls = []
    outputs = {
        ("top", "-l", "1", "-n", "0"): "CPU usage: 50% user, 20% sys, 30% idle",
        ("memory_pressure",): "System-wide memory free percentage: 40%",
    }

    def fake_run(command, *, check, capture_output, text):
        calls.append(tuple(command))
        assert check is True
        assert capture_output is True
        assert text is True
        return types.SimpleNamespace(stdout=outputs[tuple(command)])

    monkeypatch.setattr(reproduce.subprocess, "run", fake_run)
    assert reproduce._read_local_headroom() == {"cpu_idle_pct": 30.0, "memory_free_pct": 40.0}
    assert calls == [("top", "-l", "1", "-n", "0"), ("memory_pressure",)]


def test_local_headroom_guard_accepts_and_records_inclusive_thresholds(monkeypatch):
    _mock_local_platform(monkeypatch, 15.0, 25.0)
    result = check_environment_guards()
    assert result["backend"] == "local"
    assert result["cpu_idle_pct_before"] == 15.0
    assert result["cpu_idle_min_pct"] == 15.0
    assert result["memory_free_pct_before"] == 25.0
    assert result["memory_free_min_pct"] == 25.0


@pytest.mark.parametrize(
    ("cpu_idle_pct", "memory_free_pct", "message"),
    [
        (14.999, 66.0, "Local CPU guard"),
        (27.63, 24.999, "Local memory guard"),
    ],
)
def test_local_headroom_guard_rejects_values_below_threshold(
    monkeypatch, cpu_idle_pct, memory_free_pct, message
):
    _mock_local_platform(monkeypatch, cpu_idle_pct, memory_free_pct)
    with pytest.raises(RuntimeError, match=message):
        check_environment_guards()


@pytest.mark.parametrize(
    ("top_output", "memory_output"),
    [
        ("CPU usage: 50% user, 20% sys, n/a idle", "System-wide memory free percentage: 66%"),
        ("CPU usage: 50% user, 20% sys, nan% idle", "System-wide memory free percentage: 66%"),
        ("CPU usage: 50% user, 20% sys, 30% idle", "System-wide memory free percentage: 101%"),
    ],
)
def test_local_headroom_parser_fails_closed_on_bad_telemetry(top_output, memory_output):
    with pytest.raises(RuntimeError, match="Local headroom guard"):
        reproduce._parse_local_headroom(top_output, memory_output)


def test_handoff_readback_rejects_duplicate_json_keys(tmp_path):
    path = tmp_path / "handoff.json"
    path.write_bytes(b'{"row_count": 564, "row_count": 563}')
    with pytest.raises(ValueError, match="duplicate JSON object key"):
        reproduce._read_handoff_file(path)


def test_abundance_solutions_reproduce_frozen_dark_matter_target():
    gate = load_frozen_gate()
    target = omega_dm(gate)
    for f_a in (1e10, 1e12, 1e17):
        solution = solve_angle(f_a, gate)
        theta = solution.theta
        assert 0.0 < theta < math.pi
        assert solution.residual <= 1e-10
        assert solution.fd_error <= 1e-6
        assert omega_axion(theta, f_a, gate, delta=solution.delta) == pytest.approx(target, rel=1e-10)


def test_response_matches_independent_centered_difference():
    gate = load_frozen_gate()
    for f_a in (1e10, 1e12, 1e17):
        solution = solve_angle(f_a, gate)
        analytic = abundance_response(solution.theta, gate, delta=solution.delta)
        numeric = finite_difference_response(
            solution.theta, f_a, gate, delta=solution.delta
        )
        assert analytic == pytest.approx(numeric, rel=1e-6)


def test_hilltop_solver_carries_delta_at_full_float_precision():
    gate = load_frozen_gate()
    solution = solve_angle(1e10, gate)
    expected_delta = 4.5934083655263923551336528552426935e-6
    expected_response = 18482.5344211039514754388838214348
    assert solution.delta == pytest.approx(expected_delta, rel=2e-15)
    response = abundance_response(solution.theta, gate, delta=solution.delta)
    assert response == pytest.approx(expected_response, rel=2e-13)
    rounded_delta = math.pi - solution.theta
    rounded_response = abundance_response(solution.theta, gate, delta=rounded_delta)
    assert abs(rounded_response - response) / response > 1e-11
    assert solution.residual < 1e-14


def test_small_angle_branch_bisects_theta_without_delta_cancellation():
    gate = load_frozen_gate()
    f_a = 6.31e16
    solution = solve_angle(f_a, gate)
    expected_theta = 0.00156435943166435563665467299561
    expected_response = 1278.47893398415144875340063245868
    assert solution.theta == pytest.approx(expected_theta, rel=2e-14)
    response = abundance_response(solution.theta, gate, delta=solution.delta)
    assert response == pytest.approx(expected_response, rel=1e-14)
    sqrt_ai = math.sqrt(
        gate["fixed_inputs"]["A_s"]
        * gate["fixed_inputs"]["beta_iso_max"]
        / (1.0 - gate["fixed_inputs"]["beta_iso_max"])
    )
    h_iso = 2.0 * math.pi * f_a * sqrt_ai / response
    r_iso = reproduce._tensor_ratio(h_iso, gate)
    assert r_iso == pytest.approx(8.25472162849218796774014813971e-11, rel=2e-14)


def test_fixed_configuration_matches_committed_mac_reference():
    result = check_fixed_configuration(load_frozen_gate())
    assert result["theta_i"] == pytest.approx(0.93709275167925832, abs=5e-12)
    assert result["H_iso_GeV"] == pytest.approx(19362096.759355895, rel=1e-10)
    assert result["r_iso_ceiling"] == pytest.approx(6.1012356143856112e-15, rel=1e-10)


def test_full_frozen_grid_has_exact_cardinality_and_valid_scope():
    gate = load_frozen_gate()
    handoff = build_handoff(gate)
    assert handoff["gate_sha256"] == FROZEN_GATE_SHA256
    assert handoff["frozen_gate_commit"] == reproduce.FROZEN_GATE_COMMIT
    assert len(handoff["rows"]) == 564
    assert handoff["summary"]["row_count"] == 564
    assert handoff["summary"]["pq_limited_rows"] == 0
    assert handoff["summary"]["decision"] == "NO_VACUUM_GRADE"
    assert handoff["scope"] == {
        "conditional_fit_only": True,
        "candidate_vacuum_supplied": False,
        "gate_5_credit": False,
    }
    assert all(row["half_ceiling_verdict"] == "CONDITIONAL_SURVIVES" for row in handoff["rows"])
    assert all(row["double_ceiling_verdict"] == "EXCLUDED_BY_CDI" for row in handoff["rows"])


def _leaf_paths(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from _leaf_paths(child, path + (key,))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from _leaf_paths(child, path + (index,))
    else:
        yield path


def _at_path(value, path):
    for part in path:
        value = value[part]
    return value


def _set_path(value, path, replacement):
    parent = value
    for part in path[:-1]:
        parent = parent[part]
    parent[path[-1]] = replacement


def _mutated_leaf(value):
    if isinstance(value, bool):
        return not value
    if isinstance(value, float):
        return math.nextafter(value, math.inf)
    if isinstance(value, int):
        return value + 1
    if isinstance(value, str):
        return value + "!"
    return "tampered"


def test_handoff_replay_detects_each_leaf_tamper():
    gate = load_frozen_gate()
    handoff = build_handoff(gate, fa_values=(1e10, 1e12, 1e17), ratios=(0.1, 1.0))
    assert verify_handoff(handoff, handoff)
    for path in _leaf_paths(handoff):
        mutant = copy.deepcopy(handoff)
        _set_path(mutant, path, _mutated_leaf(_at_path(mutant, path)))
        assert not verify_handoff(mutant, handoff), path
    missing = copy.deepcopy(handoff)
    missing["summary"].pop("row_count")
    extra = copy.deepcopy(handoff)
    extra["unexpected"] = 1
    assert not verify_handoff(missing, handoff)
    assert not verify_handoff(extra, handoff)
    encoded = json.dumps(handoff, allow_nan=False).encode()
    assert parse_strict_json(encoded) == handoff


def _load_mutant_module(name: str, source: str, path: Path):
    module = types.ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module
    try:
        exec(compile(source, str(path), "exec"), module.__dict__)
    finally:
        sys.modules.pop(name, None)
    return module


def test_threshold_and_pq_boundary_mutants_are_killed():
    gate = load_frozen_gate()
    source_path = ROOT / "verdict.py"
    source = source_path.read_text(encoding="utf-8")
    f_i = 1e12
    d = 2.0
    beta_max = gate["fixed_inputs"]["beta_iso_max"]
    a_s = gate["fixed_inputs"]["A_s"]
    h_at_beta = 2.0 * math.pi * f_i / d * math.sqrt(a_s * beta_max / (1.0 - beta_max))
    point = {
        "f_a_GeV": 1e12,
        "f_I_GeV": f_i,
        "H_I_GeV": h_at_beta,
        "D": d,
        "n_II": 1,
        "uncorrelated": True,
        "full_dm": True,
        "pq_broken": True,
        "standard_history": True,
    }
    boundary_mutation = source.replace(
        'rel_tol=fixed["beta_iso_boundary_relative_tolerance"]',
        "rel_tol=0.0",
        1,
    )
    assert boundary_mutation != source
    boundary_module = _load_mutant_module("boundary_mutant", boundary_mutation, source_path)
    assert classify_point(point, gate)["verdict"] == "UNDETERMINED"
    near_contact = dict(point, H_I_GeV=h_at_beta * (1.0 + 1e-13))
    assert classify_point(near_contact, gate)["verdict"] == "UNDETERMINED"
    assert boundary_module.classify_point(near_contact, gate)["verdict"] != "UNDETERMINED"

    pq_source = source.replace('point["H_I_GeV"] >= pq_ceiling', 'point["H_I_GeV"] > pq_ceiling', 1)
    assert pq_source != source
    pq_module = _load_mutant_module("pq_mutant", pq_source, source_path)
    at_restoration = dict(point, H_I_GeV=2.0 * math.pi * f_i)
    assert classify_point(at_restoration, gate)["verdict"] == "PQ_RESTORED"
    assert pq_module.classify_point(at_restoration, gate)["verdict"] != "PQ_RESTORED"

    reproduce_path = ROOT / "reproduce.py"
    reproduce_source = reproduce_path.read_text(encoding="utf-8")
    response_mutation = reproduce_source.replace("(2.0 * exponent)", "(1.0 * exponent)", 1)
    assert response_mutation != reproduce_source
    response_module = _load_mutant_module("response_mutant", response_mutation, reproduce_path)
    solution = solve_angle(1e10, gate)
    mutated = response_module.abundance_response(
        solution.theta, gate, delta=solution.delta
    )
    numeric = finite_difference_response(
        solution.theta, 1e10, gate, delta=solution.delta
    )
    assert abs(mutated - numeric) / abs(numeric) > 1e-2


def test_frozen_tree_has_no_forbidden_source_token():
    forbidden = "".join(chr(codepoint) for codepoint in (111, 114, 120))
    for path in ROOT.iterdir():
        if path.is_file() and path.suffix in {".py", ".json", ".tsv", ".xml", ".md", ".csv"}:
            assert forbidden not in path.read_text(encoding="utf-8").lower(), path.name
    assert load_frozen_gate(DEFAULT_GATE)["status"] == "FROZEN_BEFORE_SWEEP"


def test_report_export_preserves_latex_subscript_braces(tmp_path, monkeypatch):
    monkeypatch.setattr(reproduce, "ROOT", tmp_path)
    handoff = {
        "rows": [{"f_a_GeV": 1e12}],
        "summary": {
            "row_count": 1,
            "f_a_count": 1,
            "fI_over_fa_count": 1,
            "min_H_iso_GeV": 1.0,
            "max_H_iso_GeV": 2.0,
            "max_r_iso_ceiling": 3.0,
            "pq_limited_rows": 0,
            "max_abundance_relative_residual": 0.0,
            "max_response_fd_relative_error": 0.0,
        },
    }
    reproduce._write_outputs(handoff)
    report = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert "$n_{II}=1$" in report
