from copy import deepcopy
import json
import math

import pytest

from reproduce import HERE, check_handoff, decay_spectrum, pressure_and_energy, pressure_cutoff, replay, serialize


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
    for file in HERE.iterdir():
        if file.is_file():
            assert banned not in file.read_bytes().lower()
    rows = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(set(rows)) == len(rows)
    assert "## Honest Open Limits" in (HERE / "report.md").read_text()
    with pytest.raises(ValueError):
        serialize({"invalid": float("nan")})


@pytest.mark.parametrize("alpha", [0.5, 2 / 3])
def test_massless_energy_moment_and_pressure(alpha):
    samples = decay_spectrum(alpha, 256, 32)
    energy = math.fsum(weight * momentum for weight, momentum in samples)
    assert energy == pytest.approx(math.gamma(1 + alpha), rel=0, abs=1e-9)
    assert pressure_and_energy(0, samples) == (0, 0)


def test_energy_correction_is_bounded_by_pressure_trace():
    spectrum = decay_spectrum(2 / 3, 128, 24)
    results = [pressure_and_energy(q, spectrum) for q in (0.01, 0.1, 1.0)]
    assert results[0][0] < results[1][0] < results[2][0]
    assert all(0 < correction < pressure for pressure, correction in results)


def test_exact_single_momentum_and_mutated_input():
    def check(momentum):
        actual = pressure_cutoff(0.1, [(1, momentum)], 40)
        assert actual == pytest.approx(1 / 3, rel=0, abs=1e-12)
    check(1.0)
    with pytest.raises(AssertionError):
        check(0.25)


def leaves(value, path=()):
    if isinstance(value, dict):
        for key, item in value.items():
            yield from leaves(item, path + (key,))
    elif isinstance(value, list):
        for key, item in enumerate(value):
            yield from leaves(item, path + (key,))
    else:
        yield path


def test_each_handoff_value_rejects_tampering(tmp_path):
    cfg = json.loads((HERE / "design_gate.json").read_text())
    cfg.update({
        "backgrounds": {"matter": [2, 3]},
        "max_one_minus_three_w": [0.01],
        "steps": [32, 64],
        "maximum_cutoff_disagreement": 0.01,
    })
    result = replay(cfg)
    out = tmp_path / "handoff.json"
    out.write_text(serialize(result))
    check_handoff(out, result)
    for path in leaves(result):
        mutated = deepcopy(result)
        parent = mutated
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] = "tampered"
        out.write_text(serialize(mutated))
        with pytest.raises(ValueError, match="differs"):
            check_handoff(out, result)
