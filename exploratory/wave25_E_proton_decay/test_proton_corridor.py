from __future__ import annotations

import copy
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

from proton_corridor import (
    build_handoff,
    classify_model,
    classify_partial_lifetime,
    load_gate,
    verify_handoff,
)


ROOT = Path(__file__).resolve().parent


def _remove_tree_contents(path: Path) -> None:
    if path.is_dir():
        for child in path.iterdir():
            _remove_tree_contents(child)
        path.rmdir()
    else:
        path.unlink()


@pytest.fixture(scope="session", autouse=True)
def remove_python_artifacts_after_session():
    yield
    for path in sorted(ROOT.rglob("__pycache__"), key=lambda item: len(item.parts), reverse=True):
        if path.exists():
            _remove_tree_contents(path)
    for path in ROOT.rglob("*.pyc"):
        if path.is_file():
            path.unlink()


def _leaf_paths(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from _leaf_paths(child, path + (key,))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from _leaf_paths(child, path + (index,))
    else:
        yield path


def _mutate_at_path(value, path):
    parent = value
    for key in path[:-1]:
        parent = parent[key]
    old = parent[path[-1]]
    if isinstance(old, bool):
        parent[path[-1]] = not old
    elif isinstance(old, (int, float)):
        parent[path[-1]] = old + 1 if isinstance(old, int) else old * 1.001
    elif isinstance(old, str):
        parent[path[-1]] = old + "_tampered"
    elif old is None:
        parent[path[-1]] = "tampered"
    else:
        raise AssertionError(f"unhandled serialized value at {path}")


def test_gate_uses_strict_json_and_frozen_baseline():
    gate = load_gate()
    assert gate["status"] == "FROZEN"
    assert gate["baseline_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    json.dumps(gate, allow_nan=False)


def test_current_limits_and_hyper_k_references_are_exact():
    gate = load_gate()
    assert gate["current_90cl_partial_lifetime_lower_limits_years"] == {
        "p_to_e_plus_pi0": 2.4e34,
        "p_to_nu_bar_K_plus": 5.9e33,
    }
    hk = gate["future_90cl_reference_sensitivities"][
        "hyper_k_10y_1tank_1_9_mton_year"
    ]
    assert hk["p_to_e_plus_pi0_years"] == 7.8e34
    assert hk["p_to_nu_bar_K_plus_years"] == 3.2e34


def test_dune_full_simulation_range_and_optimistic_estimate_are_separate():
    gate = load_gate()
    future = gate["future_90cl_reference_sensitivities"]
    assert future[
        "dune_400_kton_year_full_simulation_p_to_nu_bar_K_plus_years_range"
    ] == [8.7e33, 1.1e34]
    assert future[
        "dune_400_kton_year_background_free_approx_p_to_nu_bar_K_plus_years"
    ] == 1.3e34
    assert future["dune_p_to_e_plus_pi0"].startswith("OPEN")


def test_reachability_controls_hit_each_frozen_class():
    gate = load_gate()
    controls = {item["name"]: item for item in gate["frozen_reachability_controls"]}
    excluded = classify_model(controls["current_exclusion_control"]["input_partial_lifetime_years"], gate)
    assert all(item["current"] == "EXCLUDED_BY_CURRENT_LIMIT" for item in excluded.values())

    priority = classify_model(controls["future_test_priority_control"]["input_partial_lifetime_years"], gate)
    assert all(item["current"] == "SURVIVES_CURRENT_LIMIT" for item in priority.values())
    assert all(item["hyper_k_10y"] == "BELOW_HYPER_K_10Y_REFERENCE" for item in priority.values())
    assert priority["p_to_nu_bar_K_plus"]["dune_400_kton_year"] == "WITHIN_DUNE_FULL_SIMULATION_RANGE"

    beyond = classify_model(controls["beyond_reference_control"]["input_partial_lifetime_years"], gate)
    assert all(item["hyper_k_10y"] == "AT_OR_ABOVE_HYPER_K_10Y_REFERENCE" for item in beyond.values())


def test_headline_sensitivity_multipliers():
    handoff = build_handoff(load_gate())
    values = handoff["future_to_current_sensitivity_multipliers"]
    assert values["hyper_k_p_to_e_plus_pi0"] == 3.25
    assert math.isclose(values["hyper_k_p_to_nu_bar_K_plus"], 5.423728813559, rel_tol=0, abs_tol=1e-12)
    assert values["dune_full_simulation_p_to_nu_bar_K_plus"] == [
        1.474576271186,
        1.864406779661,
    ]
    assert values["dune_background_free_p_to_nu_bar_K_plus"] == 2.203389830508


def test_mutating_a_frozen_current_limit_changes_the_classification():
    gate = load_gate()
    lifetime = 1.0e34
    before = classify_partial_lifetime("p_to_e_plus_pi0", lifetime, gate)
    changed_gate = copy.deepcopy(gate)
    changed_gate["current_90cl_partial_lifetime_lower_limits_years"][
        "p_to_e_plus_pi0"
    ] = 5.0e33
    after = classify_partial_lifetime("p_to_e_plus_pi0", lifetime, changed_gate)
    assert before["current"] == "EXCLUDED_BY_CURRENT_LIMIT"
    assert after["current"] == "SURVIVES_CURRENT_LIMIT"


def test_nonpositive_nonfinite_or_unknown_inputs_are_rejected():
    gate = load_gate()
    for invalid in (0, -1, math.inf, -math.inf, math.nan):
        with pytest.raises(ValueError):
            classify_partial_lifetime("p_to_e_plus_pi0", invalid, gate)
    with pytest.raises(ValueError):
        classify_partial_lifetime("unknown", 1.0e35, gate)
    with pytest.raises(ValueError):
        classify_model({"p_to_e_plus_pi0": 1.0e35}, gate)


def test_serialized_handoff_matches_frozen_recomputation():
    with (ROOT / "handoff.json").open(encoding="utf-8") as stream:
        handoff = json.load(stream)
    json.dumps(handoff, allow_nan=False)
    verify_handoff(handoff, load_gate())


def test_tampering_any_serialized_handoff_leaf_is_detected():
    gate = load_gate()
    original = build_handoff(gate)
    paths = list(_leaf_paths(original))
    assert paths
    for path in paths:
        mutated = copy.deepcopy(original)
        _mutate_at_path(mutated, path)
        with pytest.raises(AssertionError):
            verify_handoff(mutated, gate)


def test_reproduce_entrypoint_emits_the_checked_handoff():
    env = os.environ.copy()
    env.update(
        {
            "OMP_NUM_THREADS": "2",
            "OPENBLAS_NUM_THREADS": "2",
            "MKL_NUM_THREADS": "2",
            "TORCH_NUM_THREADS": "4",
            "ELAN_OFFLINE": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )
    result = subprocess.run(
        [sys.executable, str(ROOT / "reproduce.py")],
        cwd=ROOT,
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    assert json.loads(result.stdout) == build_handoff(load_gate())


def test_decisions_are_unique_and_report_ends_with_open_limits():
    rows = (ROOT / "decisions.tsv").read_text(encoding="utf-8").splitlines()
    ids = [row.split("\t", 1)[0] for row in rows[1:]]
    assert len(ids) == len(set(ids))
    report = (ROOT / "report.md").read_text(encoding="utf-8")
    headings = [line for line in report.splitlines() if line.startswith("#")]
    assert headings[-1] == "## Honest Open Limits"
    assert all(label in report for label in ("VERIFIED_PASS", "MAJOR", "OPEN"))


def test_lane_files_do_not_contain_the_forbidden_token():
    forbidden = "".join((chr(111), chr(114), chr(120)))
    for path in ROOT.rglob("*"):
        if path.is_file():
            assert forbidden not in path.read_text(encoding="utf-8").lower()


def test_latest_commit_message_does_not_contain_the_forbidden_token():
    forbidden = "".join((chr(111), chr(114), chr(120)))
    message = subprocess.run(
        ["git", "log", "-1", "--format=%B"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.lower()
    assert forbidden not in message
