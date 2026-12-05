from copy import deepcopy
from decimal import Decimal
from fractions import Fraction
import hashlib
from pathlib import Path
import subprocess

import pytest

from reproduce import (
    HERE,
    evaluate,
    read_json,
    replay,
    require_handoff,
    scaled_scalar_bounds,
    serialize,
)


LEAN = Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
DESIGN = read_json(HERE / "design_gate.json")
CANDIDATES = read_json(HERE / "synthetic_candidates.json")


@pytest.fixture(scope="session", autouse=True)
def clean_local_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), reverse=True):
        if not any(path.iterdir()):
            path.rmdir()


def test_frozen_design_and_strict_output():
    digest = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    assert digest == "82381d1a2b722d285d7e41a80369e5138f4915fd3af57a77320d8b3b1cabe0d9"
    banned = bytes((111, 114, 120))
    for path in HERE.iterdir():
        if path.is_file():
            assert banned not in path.read_bytes().lower(), path
        if path.suffix == ".json":
            read_json(path)
    with pytest.raises(ValueError):
        serialize({"invalid": float("nan")})
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(set(rows)) == len(rows)
    assert "## Honest Open Limits" in (HERE / "report.md").read_text()


@pytest.mark.parametrize("invalid", ['{"x": NaN}', '{"x": Infinity}', '{"x": 1, "x": 2}'])
def test_invalid_json_rejected(tmp_path, invalid):
    path = tmp_path / "invalid.json"
    path.write_text(invalid)
    with pytest.raises(ValueError):
        read_json(path)


@pytest.mark.parametrize(
    ("name", "decision"),
    [
        ("sm_plateau_1", "WITHIN_95_SCREEN"),
        ("sm_plateau_6", "WITHIN_95_SCREEN"),
        ("sm_plateau_7", "TENSION_95"),
        ("sm_plateau_7_diluted_twice", "WITHIN_95_SCREEN"),
        ("mixed_6_plateau_plus_1_g60", "TENSION_95"),
        ("missing_thermal_history", "OPEN"),
        ("unknown_remainder_blows_no_exclusion", "OPEN"),
        ("unknown_remainder_preserves_excluding_lower", "TENSION_95"),
        ("interval_crosses_limit", "OPEN"),
    ],
)
def test_scope_and_decision(name, decision):
    assert evaluate(CANDIDATES[name], DESIGN)["decision"] == decision


def test_exact_outward_bounds_and_forecast_edges():
    scale = 10**12
    lower, upper = scaled_scalar_bounds(Fraction(427, 4), 1, DESIGN)
    assert (lower, upper) == (26772117683, 26772117684)
    exact_cube = Fraction(4, 7) ** 3 * Fraction(43, 427) ** 4
    assert Fraction(lower, scale) ** 3 < exact_cube < Fraction(upper, scale) ** 3
    result = replay(DESIGN, CANDIDATES)
    assert result["observed"]["first_certified_sm_plateau_count_above"] == 7
    expected_counts = {
        "SO_PLANCK_NOMINAL": (5, 14, 18),
        "SO_PLANCK_GOAL": (4, 10, 13),
        "CMB_S4_HISTORICAL_DESIGN": (2, 6, 8),
    }
    for scenario, counts in expected_counts.items():
        cuts = result["forecasts"][scenario]["cuts"]
        for (key, multiplier), count in zip(DESIGN["forecast_multipliers"].items(), counts):
            threshold = Fraction(cuts[key]["delta_neff_threshold"])
            assert cuts[key]["first_certified_sm_plateau_count_above"] == count
            assert Fraction((count - 1) * upper, scale) < threshold < Fraction(count * lower, scale)
            assert threshold == Fraction(result["forecasts"][scenario]["sigma"]) * Fraction(multiplier)


def assert_seven_within(candidate):
    assert evaluate(candidate, DESIGN)["decision"] == "WITHIN_95_SCREEN"


def test_entropy_mutation_breaks_replay_expectation():
    candidate = deepcopy(CANDIDATES["sm_plateau_7_diluted_twice"])
    assert_seven_within(candidate)
    candidate["groups"][0]["dilution"] = [1, 1]
    with pytest.raises(AssertionError):
        assert_seven_within(candidate)
    assert evaluate(candidate, DESIGN)["decision"] == "TENSION_95"


def test_missing_group_evidence_and_negative_remainder():
    candidate = deepcopy(CANDIDATES["sm_plateau_6"])
    candidate["remainder_delta_neff_upper"] = -1
    with pytest.raises(ValueError, match="cannot be negative"):
        evaluate(candidate, DESIGN)
    candidate["groups"][0]["evidence"] = ""
    with pytest.raises(ValueError, match="requires evidence"):
        evaluate(candidate, DESIGN)


def leaf_paths(tree, prefix=()):
    if isinstance(tree, dict):
        for key, value in tree.items():
            yield from leaf_paths(value, (*prefix, key))
    else:
        yield prefix


def test_every_serialized_leaf_rejects_tamper(tmp_path):
    expected = replay(DESIGN, CANDIDATES)
    require_handoff(HERE / "handoff.json", expected)
    tampered_path = tmp_path / "handoff.json"
    for path in leaf_paths(expected):
        tampered = deepcopy(expected)
        parent = tampered
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] = "tampered"
        tampered_path.write_text(serialize(tampered))
        with pytest.raises(ValueError, match="differs from deterministic replay"):
            require_handoff(tampered_path, expected)


def run_lean(path):
    return subprocess.run(
        [str(LEAN), str(path)],
        cwd=path.parent,
        check=False,
        capture_output=True,
        text=True,
    )


def test_pure_init_cutoffs():
    version = subprocess.check_output([str(LEAN), "--version"], text=True)
    assert "version 4.36.0," in version
    source = HERE / "ActCutoff.lean"
    code = source.read_text()
    assert [line for line in code.splitlines() if line.startswith("import ")] == ["import Init"]
    assert "sorry" not in code and "native_decide" not in code
    result = run_lean(source)
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stderr == ""
    assert len(result.stdout.splitlines()) == 3
    assert result.stdout.count("does not depend on any axioms") == 3


@pytest.mark.parametrize(
    ("original", "mutated"),
    [
        ("signalCube 6 100 < limitCube 1 17", "signalCube 7 100 < limitCube 1 17"),
        ("limitCube 1 17 < signalCube 7 100", "limitCube 1 17 < signalCube 6 100"),
        ("signalCube 7 100 < limitCube 2 17", "signalCube 7 100 < limitCube 1 17"),
    ],
)
def test_lean_mutations_fail_live(tmp_path, original, mutated):
    source = (HERE / "ActCutoff.lean").read_text()
    assert source.count(original) == 1
    path = tmp_path / "Mutated.lean"
    path.write_text(source.replace(original, mutated))
    result = run_lean(path)
    assert result.returncode == 1, result.stdout + result.stderr
    assert "the proposition" in result.stdout and "false" in result.stdout
