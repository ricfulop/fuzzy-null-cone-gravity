from copy import deepcopy
from fractions import Fraction
import json

import pytest

from reproduce import HERE, branching_cutoff, integrate, reject_constant, replay, serialize, verify_handoff


DESIGN = json.loads((HERE / "design_gate.json").read_text(), parse_constant=reject_constant)


@pytest.fixture(scope="session", autouse=True)
def cleanup_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), reverse=True):
        if not any(path.iterdir()):
            path.rmdir()


def test_hygiene():
    banned = bytes((111, 114, 120))
    for path in HERE.iterdir():
        if path.is_file():
            assert banned not in path.read_bytes().lower(), path
        if path.suffix == ".json":
            json.loads(path.read_text(), parse_constant=reject_constant)
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(rows) == len(set(rows))
    assert "## Honest Open Limits" in (HERE / "report.md").read_text()
    with pytest.raises(ValueError):
        serialize({"invalid": float("inf")})


@pytest.mark.parametrize("injected", [0.01, 1, 100])
def test_analytic_pure_modulus_limit(injected):
    actual, pure = branching_cutoff(0.17, 10.75, 10.75, 0, injected)
    assert actual == pure
    assert pure == pytest.approx(float(Fraction(119, 4419)), abs=1e-15)


def require_double_shift(visible):
    ceiling, pure = branching_cutoff(0.17, 10.75, 60, visible, 1)
    assert ceiling == 2 * pure


def test_initial_radiation_mutation():
    require_double_shift(1)
    with pytest.raises(AssertionError):
        require_double_shift(0)


def test_nonexpanding_oracle_and_expansion_monotonicity():
    zero_hubble = integrate(0, 1, 64, [1, 2])
    moving = integrate(3, 1, 64, [1, 2])
    assert zero_hubble == pytest.approx([0.6321205588285577, 0.8646647167633873], abs=1e-9)
    assert moving[1] > moving[0] > zero_hubble[0]


def paths(value, parent=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from paths(child, parent + (key,))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from paths(child, parent + (index,))
    else:
        yield parent


def test_all_handoff_leaves_reject_tampering(tmp_path):
    tiny = {
        **DESIGN,
        "initial_hubble_over_decay_width": [3],
        "initial_visible_over_modulus_energy": [0, 1],
        "time_steps_per_decay_time": [32, 64],
        "checkpoints_in_decay_times": [1, 2],
        "max_abs_branching_disagreement": 1,
    }
    expected = replay(tiny)
    out = tmp_path / "handoff.json"
    out.write_text(serialize(expected))
    verify_handoff(out, expected)
    for path in paths(expected):
        corrupt = deepcopy(expected)
        container = corrupt
        for point in path[:-1]:
            container = container[point]
        container[path[-1]] = "tampered"
        out.write_text(serialize(corrupt))
        with pytest.raises(ValueError, match="differs"):
            verify_handoff(out, expected)
