from __future__ import annotations

import copy
import json
import math
import types
from pathlib import Path

import pytest

import reproduce
from gate_contract import DEFAULT_GATE, load_frozen_gate, parse_strict_json
from reproduce import (
    abundance_response,
    build_handoff,
    check_fixed_configuration,
    check_environment_guards,
    finite_difference_response,
    omega_axion,
    omega_dm,
    solve_theta,
    verify_handoff,
)
from verdict import classify_point


ROOT = Path(__file__).parent


def _mock_local_platform(monkeypatch, load_reader):
    monkeypatch.setattr(reproduce, "sys", types.SimpleNamespace(platform="darwin"))
    monkeypatch.setattr(reproduce, "os", types.SimpleNamespace(getloadavg=load_reader))


def test_local_load_guard_accepts_and_records_load_below_limit(monkeypatch):
    _mock_local_platform(monkeypatch, lambda: (23.999, 20.0, 18.0))
    result = check_environment_guards()
    assert result["backend"] == "local"
    assert result["load_1m_before"] == 23.999
    assert result["load_guard_limit_exclusive"] == 24.0


@pytest.mark.parametrize("load_1m", [24.0, 24.001, math.inf, math.nan])
def test_local_load_guard_rejects_limit_contacts_and_nonfinite_values(monkeypatch, load_1m):
    _mock_local_platform(monkeypatch, lambda: (load_1m, 20.0, 18.0))
    with pytest.raises(RuntimeError, match="Local load guard"):
        check_environment_guards()


def test_local_load_guard_fails_closed_when_load_average_is_unavailable(monkeypatch):
    def unavailable():
        raise OSError("fixture: load average unavailable")

    _mock_local_platform(monkeypatch, unavailable)
    with pytest.raises(RuntimeError, match="unable to read the 1-minute load average"):
        check_environment_guards()


def test_abundance_solutions_reproduce_frozen_dark_matter_target():
    gate = load_frozen_gate()
    target = omega_dm(gate)
    for f_a in (1e10, 1e12, 1e17):
        theta, residual, fd_error = solve_theta(f_a, gate)
        assert 0.0 < theta < math.pi
        assert residual <= 1e-10
        assert fd_error <= 1e-6
        assert omega_axion(theta, f_a, gate) == pytest.approx(target, rel=1e-10)


def test_response_matches_independent_centered_difference():
    gate = load_frozen_gate()
    for f_a in (1e10, 1e12, 1e17):
        theta, _, _ = solve_theta(f_a, gate)
        analytic = abundance_response(theta, gate)
        numeric = finite_difference_response(theta, f_a, gate)
        assert analytic == pytest.approx(numeric, rel=1e-6)


def test_fixed_configuration_matches_committed_mac_reference():
    result = check_fixed_configuration(load_frozen_gate())
    assert result["theta_i"] == pytest.approx(0.93709275167925832, abs=5e-12)
    assert result["H_iso_GeV"] == pytest.approx(19362096.759355895, rel=1e-10)
    assert result["r_iso_ceiling"] == pytest.approx(6.1012356143856112e-15, rel=1e-10)


def test_full_frozen_grid_has_exact_cardinality_and_valid_scope():
    gate = load_frozen_gate()
    handoff = build_handoff(gate)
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
    exec(compile(source, str(path), "exec"), module.__dict__)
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
    beta_mutation = source.replace('beta <= fixed["beta_iso_max"]', 'beta < fixed["beta_iso_max"]', 1)
    assert beta_mutation != source
    beta_module = _load_mutant_module("beta_mutant", beta_mutation, source_path)
    assert classify_point(point, gate)["verdict"] == "CONDITIONAL_SURVIVES"
    assert beta_module.classify_point(point, gate)["verdict"] == "EXCLUDED_BY_CDI"

    pq_source = source.replace('point["H_I_GeV"] >= pq_ceiling', 'point["H_I_GeV"] > pq_ceiling', 1)
    assert pq_source != source
    pq_module = _load_mutant_module("pq_mutant", pq_source, source_path)
    at_restoration = dict(point, H_I_GeV=2.0 * math.pi * f_i)
    assert classify_point(at_restoration, gate)["verdict"] == "PQ_RESTORED"
    assert pq_module.classify_point(at_restoration, gate)["verdict"] != "PQ_RESTORED"

    reproduce_path = ROOT / "reproduce.py"
    reproduce_source = reproduce_path.read_text(encoding="utf-8")
    response_mutation = reproduce_source.replace("(7.0 / 3.0)", "(2.0 / 3.0)", 1)
    assert response_mutation != reproduce_source
    response_module = _load_mutant_module("response_mutant", response_mutation, reproduce_path)
    theta, _, _ = solve_theta(1e10, gate)
    mutated = response_module.abundance_response(theta, gate)
    numeric = finite_difference_response(theta, 1e10, gate)
    assert abs(mutated - numeric) / abs(numeric) > 1e-2


def test_frozen_tree_has_no_forbidden_source_token():
    forbidden = "".join(chr(codepoint) for codepoint in (111, 114, 120))
    for path in ROOT.iterdir():
        if path.is_file() and path.suffix in {".py", ".json", ".tsv", ".xml", ".md", ".csv"}:
            assert forbidden not in path.read_text(encoding="utf-8").lower(), path.name
    assert load_frozen_gate(DEFAULT_GATE)["status"] == "FROZEN_BEFORE_SWEEP"
