from copy import deepcopy
import json
from pathlib import Path

import numpy as np
import pytest

from reproduce import (
    block_diagnostics, connected, design, exact_truth, serialize, simulate, state_moments,
    summarize, verify_handoff,
)


@pytest.fixture(scope="session", autouse=True)
def clean_bytecode():
    yield
    for cache in Path(__file__).resolve().parent.rglob("__pycache__"):
        for path in cache.glob("*.pyc"):
            path.unlink()
        cache.rmdir()


@pytest.mark.parametrize("z,probabilities", [
    ("1/2", [5/8, 1/8, 1/8, 1/8]), ("1/20", [2/5, 7/20, 1/8, 1/8]),
])
def test_exact_truth_from_tensor_enumeration(z, probabilities):
    h = np.diag([1, -1, 0]) / np.sqrt(2)
    q = [0*h, h/2, 1j*h/2, -h/2]
    w = np.asarray(probabilities) * [1, -1, 1j, -1j]
    w /= w.sum()
    plus = sum(a * b for a, b in zip(w, q, strict=True))
    minus = sum(a * b.conj() for a, b in zip(w, q, strict=True))
    moment = sum(a * np.trace(b.conj() @ b) for a, b in zip(w, q, strict=True))
    real, imag = exact_truth(z)
    assert moment - np.trace(minus @ plus) == pytest.approx(complex(real, imag))


def test_common_phase_and_mutated_minus():
    totals = np.array([1+1j, -.5, .5, .25j])
    assert connected(totals) == pytest.approx(.125)
    totals[2] = totals[1].conjugate()
    assert connected(totals) != pytest.approx(.125)


def test_singular_denominator_classifies_hold_without_warning():
    moments = state_moments()[np.array([[0, 1, 0, 1]])]
    assert block_diagnostics(moments, 1, (0, 0), 1.96, 5).tolist() == [0, 0, 1, 1]


def test_threshold_reachability_and_each_decisive_mutation():
    def row(real, imag, hold):
        return {"cover_real": real, "cover_imag": imag, "phase_hold": hold}

    def cases():
        return [
            {"replicates": 20, "block_results": [row(19, 19, 0)]},
            {"replicates": 20, "block_results": [row(9, 8, 0), row(19, 19, 0)]},
            {"replicates": 20, "block_results": [row(0, 0, 20), row(0, 0, 19)]},
        ]

    gate = design()["gate"]
    assert summarize(cases(), gate)["verdict"] == "SYNTHETIC-PASS"
    for case, block, key, value in [
        (0, 0, "cover_real", 17), (1, 1, "cover_imag", 17),
        (1, 0, "cover_real", 18), (1, 1, "phase_hold", 2), (2, 1, "phase_hold", 17),
    ]:
        changed = cases()
        changed[case]["block_results"][block][key] = value
        assert summarize(changed, gate)["verdict"] == "SYNTHETIC-HOLD"


def test_handoff_summary_schema_and_strict_serialization():
    values = {"verdict": "SYNTHETIC-PASS", "iid_min_coverage": .95,
              "sticky_block_min_coverage": .95, "sticky_min_coverage_gain": .5,
              "sticky_phase_hold": 0, "weak_phase_hold": .95, "ikkt_samples": 0}
    assert json.loads(serialize(values)) == values
    for field in values:
        changed = values | {field: float("nan")}
        with pytest.raises(ValueError):
            serialize(changed)


def test_each_nested_handoff_field_is_tamper_checked_by_deterministic_replay():
    config = design() | {"replicates": 2, "samples_per_replicate": 256}

    def replay():
        rng = np.random.default_rng(config["seed"])
        cases = [simulate(case, config, rng) for case in config["cases"]]
        return {"cases": cases, "summary": summarize(cases, config["gate"])}

    def paths(tree):
        if isinstance(tree, (dict, list)):
            items = tree.items() if isinstance(tree, dict) else enumerate(tree)
            for key, child in items:
                yield (key,)
                yield from ((key, *rest) for rest in paths(child))

    expected = replay()
    candidate = json.loads(serialize(replay()))
    verify_handoff(candidate, expected)
    for path in paths(candidate):
        changed = deepcopy(candidate)
        container = changed
        for key in path[:-1]:
            container = container[key]
        container[path[-1]] = None
        with pytest.raises(ValueError, match="disagrees"):
            verify_handoff(changed, expected)


def test_hygiene():
    lane = Path(__file__).resolve().parent
    banned = "".join(map(chr, (111, 114, 120)))
    paths = [p for p in lane.iterdir() if p.is_file()]
    assert all(banned not in path.read_text().lower() for path in paths)
    assert all(path.suffix in {".md", ".json", ".py", ".tsv", ".xml"} for path in paths)
    rows = (lane / "decisions.tsv").read_text().splitlines()[1:]
    assert len({row.split("\t")[0] for row in rows}) == len(rows)
