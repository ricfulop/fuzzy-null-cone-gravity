from __future__ import annotations

import copy
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

from proton_corridor import (
    build_handoff,
    classify_interval,
    load_gate,
    partial_width_interval_GeV,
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
    elif isinstance(old, int):
        parent[path[-1]] = old + 1
    elif isinstance(old, float):
        parent[path[-1]] = old * 1.001
    elif isinstance(old, str):
        parent[path[-1]] = old + "_tampered"
    elif old is None:
        parent[path[-1]] = "tampered"
    else:
        raise AssertionError(f"unhandled serialized value at {path}")


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_narrowed_gate_is_strict_json_and_preserves_presteer_freeze():
    gate = load_gate()
    assert gate["status"] == "FROZEN"
    assert gate["baseline_commit"] == "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca"
    assert gate["scope_amendment"]["sweeps_before_amendment"] == 0
    assert (ROOT / gate["scope_amendment"]["preserved_as"]).is_file()
    amendment = gate["post_freeze_amendment"]
    frozen_gate = ROOT / amendment["preserved_frozen_gate"]
    old_handoff = ROOT / amendment["preserved_pre_amendment_handoff"]
    assert _sha256(frozen_gate) == amendment["superseded_gate_sha256"]
    assert _sha256(old_handoff) == amendment["superseded_handoff_sha256"]
    assert amendment["sweeps_before_amendment"] == 0
    assert gate["schema"] == "wave25.proton_decay_e1b_gate.v3"
    json.dumps(gate, allow_nan=False)


def test_channel_scope_and_m02_full_gate_are_explicit():
    gate = load_gate()
    assert gate["scope"]["channel"] == "p_to_nu_bar_K_plus"
    assert gate["scope"]["amplitude_sources_in_scope"] == [
        "dimension5_color_triplet_exchange_after_sfermion_and_ino_dressing",
        "dimension4_RPV_contributions_including_bilinears",
    ]
    required = gate["scope"]["M02_full_gate_also_requires"]
    assert "p_to_e_plus_pi0_partial_lifetime_from_E1a" in required
    assert "dimension6_gauge_KK_and_RPV_squark_exchange" in required


def test_current_and_future_partial_lifetime_inputs_are_frozen():
    gate = load_gate()
    assert gate["current_90cl_partial_lifetime_lower_limit_years"] == 5.9e33
    future = gate["future_90cl_reference_sensitivities"]
    assert future["hyper_k_10y_1tank_1_9_mton_year_partial_lifetime_years"] == 3.2e34
    assert future[
        "dune_400_kton_year_p_to_nu_bar_K_plus_partial_lifetime_years"
    ] == 1.3e34
    assert "dune_400_kton_year_full_simulation_partial_lifetime_years_range" not in future
    assert "dune_400_kton_year_background_free_partial_lifetime_years" not in future


def test_reachability_controls_hit_fail_pass_hold_and_future_classes():
    gate = load_gate()
    controls = {
        item["name"]: item["partial_lifetime_interval_years"]
        for item in gate["frozen_reachability_controls"]
    }
    assert classify_interval(*controls["excluded_current_control"], gate)[
        "current_limit"
    ] == "FAIL_CURRENT_LIMIT"
    priority = classify_interval(
        *controls["current_pass_and_future_priority_control"], gate
    )
    assert priority["current_limit"] == "PASS_CURRENT_LIMIT"
    assert priority["hyper_k_10y_reference"] == "BELOW_HYPER_K_REFERENCE"
    assert priority["dune_400_kton_year_p_to_nu_bar_K_plus_90cl"] == (
        "BELOW_DUNE_K_NU_90CL_REFERENCE"
    )
    assert classify_interval(*controls["current_hold_control"], gate)[
        "current_limit"
    ] == "HOLD_CURRENT_LIMIT"
    beyond = classify_interval(*controls["beyond_future_reference_control"], gate)
    assert beyond["current_limit"] == "PASS_CURRENT_LIMIT"
    assert beyond["hyper_k_10y_reference"] == "AT_OR_ABOVE_HYPER_K_REFERENCE"
    assert beyond["dune_400_kton_year_p_to_nu_bar_K_plus_90cl"] == (
        "AT_OR_ABOVE_DUNE_K_NU_90CL_REFERENCE"
    )
    assert beyond["full_m02_c4"] == "NOT_ASSESSED_BY_THIS_SUBGATE"


def test_current_limit_equality_is_unresolved_not_excluded():
    gate = load_gate()
    at_limit = gate["current_90cl_partial_lifetime_lower_limit_years"]
    assert classify_interval(at_limit, at_limit, gate)["current_limit"] == (
        "HOLD_CURRENT_LIMIT"
    )


def test_reported_sensitivity_multipliers_are_reproducible():
    values = build_handoff(load_gate())["future_to_current_sensitivity_multipliers"]
    assert values["hyper_k"] == 5.423728813559
    assert values["dune_p_to_nu_bar_K_plus_90cl"] == 2.203389830508


def test_partial_width_conversion_uses_frozen_constants_and_ordering():
    gate = load_gate()
    tau_lower, tau_upper = 6.1e33, 1.0e34
    width_lower, width_upper = partial_width_interval_GeV(tau_lower, tau_upper, gate)
    constants = gate["rate_conversion"]
    expected_lower = constants["hbar_GeV_seconds"] / (
        tau_upper * constants["seconds_per_julian_year"]
    )
    expected_upper = constants["hbar_GeV_seconds"] / (
        tau_lower * constants["seconds_per_julian_year"]
    )
    assert math.isclose(width_lower, expected_lower, rel_tol=1e-15)
    assert math.isclose(width_upper, expected_upper, rel_tol=1e-15)
    current_width = build_handoff(gate)["current_limit_partial_width_GeV_upper_bound"]
    assert math.isclose(current_width, expected_lower * tau_upper / 5.9e33, rel_tol=1e-15)


def test_mutating_the_frozen_current_limit_changes_the_subgate():
    gate = load_gate()
    interval = [6.0e33, 8.0e33]
    before = classify_interval(*interval, gate)["current_limit"]
    mutated = copy.deepcopy(gate)
    mutated["current_90cl_partial_lifetime_lower_limit_years"] = 6.1e33
    after = classify_interval(*interval, mutated)["current_limit"]
    assert before == "PASS_CURRENT_LIMIT"
    assert after == "HOLD_CURRENT_LIMIT"


def test_invalid_or_ambiguous_lifetime_intervals_are_rejected():
    gate = load_gate()
    for interval in (
        (0, 1),
        (-1, 1),
        (2, 1),
        (1, math.inf),
        (math.nan, 2),
        (True, True),
        (False, 1),
        (10**400, 10**400),
    ):
        with pytest.raises(ValueError):
            classify_interval(*interval, gate)
        with pytest.raises(ValueError):
            partial_width_interval_GeV(*interval, gate)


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
