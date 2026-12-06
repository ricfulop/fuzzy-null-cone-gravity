import json
import math
from pathlib import Path

import pytest

from reproduce import GATE, canonical, consistency, envelope, verify_handoff


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    folder = Path(__file__).parent
    for path in folder.rglob("*.pyc"):
        path.unlink()
    for path in sorted(folder.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        path.rmdir()


def test_source_freeze_and_hygiene():
    gate = json.loads(GATE.read_text())
    assert gate["radius_pairs_um"] == [[32, 16], [40, 20], [50, 25]]
    assert gate["summary_rows"][3] == [32, 0.963, 0.661, 272.71]
    assert gate["diagnostic_delta_chi2"] == 6.17
    banned = bytes((111, 114, 120))
    for path in GATE.parent.iterdir():
        if path.is_file():
            raw = path.read_bytes()
            assert banned not in raw.lower()
            assert all(byte in (9, 10) or 32 <= byte != 127 for byte in raw)
            if path.suffix == ".json":
                canonical(json.loads(raw))
    decisions = (GATE.parent / "decisions.tsv").read_text().splitlines()[1:]
    assert len(decisions) == len(set(decisions))


def test_reachable_threshold_and_cancelling_mutant():
    result = envelope(100, 1, [(0, 0.2), (0, 1)], 6.17)
    assert result == pytest.approx((16, 36, math.sqrt(116) - math.sqrt(106.17)))
    mutated = envelope(100, 1, [(0, 0.2), (0, 0.2)], 6.17)
    assert mutated == (0, 100, 0)


def test_endpoints_against_direct_vectors():
    summaries = [(0.8, 0.5), (0.25, 0.4)]
    lower, upper, _ = envelope(16, 2, summaries, 1)
    # Templates have parallel components 1.6 and 0.78125 along the residual.
    residual_x = 4 - 1.6 - 0.78125
    u_y = math.sqrt(16 - 1.6**2)
    v_y = math.sqrt(25 - 0.78125**2)
    assert lower == pytest.approx(residual_x**2 + (u_y - v_y)**2 - 16)
    assert upper == pytest.approx(residual_x**2 + (u_y + v_y)**2 - 16)


@pytest.mark.parametrize(
    "summaries",
    [
        [(0, 1)],
        [(0, 1), (0, 1), (0, 0.1)],
        [(0, -1), (0, 1)],
        [(0, 0), (0, 1)],
        [(0, True), (0, 1)],
        [(True, 1), (0, 1)],
        [(0, math.inf), (0, 1)],
        [(math.nan, 1), (0, 1)],
    ],
)
def test_rejects_unsupported_shell_summaries(summaries):
    with pytest.raises(ValueError):
        envelope(100, 1, summaries, 6.17)


@pytest.mark.parametrize(
    "null_chi2,alpha,threshold",
    [(0, 1, 6.17), (True, 1, 6.17), (100, True, 6.17), (100, 1, -1)],
)
def test_rejects_invalid_likelihood_scalars(null_chi2, alpha, threshold):
    with pytest.raises(ValueError):
        envelope(null_chi2, alpha, [(0, 1), (0, 1)], threshold)


def test_consistency_guard_changes_under_chi2_mutation():
    gate = {"null_chi2": 100, "relative_rounding_guard_alpha_and_sigma": 0.005,
            "absolute_rounding_guard_chi2_difference": 0.01}
    row = [10, 4, 2, 96]
    assert consistency(row, gate)["consistent_after_rounding_guard"]
    assert not consistency([10, 4, 2, 95], gate)["consistent_after_rounding_guard"]


def test_all_handoff_fields_are_tamper_checked(tmp_path):
    from copy import deepcopy

    expected = {"design_sha256": "x", "diagnostic_delta_chi2": 6.17, "pairs": [
        {"radius_um": 32, "delta_chi2_lower": 4, "delta_chi2_upper": 5,
         "idealized_omission_norm_budget": 0, "idealized_threshold_cleared": False,
         "marginal_consistency": [
             {"tabulated_drop": 3, "common_gaussian_drop": 2,
              "consistent_after_rounding_guard": False}],
         "laboratory_exclusion": False},
    ], "vacuum_level_gate5_credit": False}

    def paths(node, parents=()):
        if isinstance(node, dict):
            for key, child in node.items():
                yield from paths(child, (*parents, key))
        elif isinstance(node, list):
            for index, child in enumerate(node):
                yield from paths(child, (*parents, index))
        else:
            yield parents

    path = tmp_path / "handoff.json"
    path.write_text(canonical(expected) + "\n")
    verify_handoff(path, expected)
    for keys in paths(expected):
        amended = deepcopy(expected)
        parent = amended
        for key in keys[:-1]:
            parent = parent[key]
        parent[keys[-1]] = None
        path.write_text(canonical(amended) + "\n")
        with pytest.raises(ValueError):
            verify_handoff(path, expected)
