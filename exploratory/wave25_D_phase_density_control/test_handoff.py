from copy import deepcopy
import itertools

import pytest

from benchmark import PhaseControl, piecewise_phase, quadrature_slope, quartic_phase
from reproduce import HERE, read_json, summarize, verify_handoff


def leaves(node, prefix=()):
    if isinstance(node, dict):
        for key, value in node.items():
            yield from leaves(value, prefix + (key,))
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from leaves(value, prefix + (index,))
    else:
        yield prefix


def test_every_handoff_leaf_rejects_tampering():
    original = read_json("handoff.json")
    for path in leaves(original):
        altered = deepcopy(original)
        parent = altered
        for key in path[:-1]:
            parent = parent[key]
        parent[path[-1]] = "tampered"
        with pytest.raises(ValueError, match="differs from replay"):
            verify_handoff(altered)


def test_archived_headlines():
    result = verify_handoff(read_json("handoff.json"))
    assert (result["sample_passes"], result["numerical_oracle_passes"]) == (0, 7)
    strong = result["cases"]["strong_normal/quartic_phase"]["resolutions"][-1]
    assert strong["direct_to_method_rmse"] == pytest.approx(38.0756271764)
    assert strong["relative_rmse"] == pytest.approx(6.5688322296)
    mixture = result["cases"]["negative_mixture/quartic_phase"]
    assert mixture["resolutions"][-1]["oracle_relative_error"] == pytest.approx(1.3849743794)


def test_measured_oracle_replays():
    controls = {
        config["name"]: PhaseControl(**config) for config in read_json("design_gate.json")["cases"]
    }
    methods = {method.__name__: method for method in (piecewise_phase, quartic_phase)}
    rows = read_json("measurements.json")
    for (name, width), group in itertools.groupby(rows, key=lambda row: (row["case"], row["width"])):
        control = controls[name]
        cutoff = 8 * control.variance**0.5 + control.shift
        slopes = [quadrature_slope(control, (index + 0.5) * width, width)
                  for index in range(round(cutoff / width))]
        for row in group:
            moment = methods[row["method"]](slopes, width)
            relative_error = abs(moment - control.truth) / abs(control.truth)
            assert relative_error == pytest.approx(row["oracle_error"], abs=3e-12)


def test_mutated_input_changes_verdict_or_rejects():
    rows = read_json("measurements.json")
    gate = read_json("design_gate.json")
    gate["max_relative_rmse"] = 10
    assert summarize(rows, gate)["sample_passes"] == 1
    rows[0]["truth"] *= -1
    with pytest.raises(ValueError, match="frozen case"):
        summarize(rows, gate)


def test_package_hygiene():
    for path in HERE.iterdir():
        if path.is_file():
            assert bytes((111, 114, 120)) not in path.read_bytes().lower(), path.name
            if path.suffix == ".json":
                read_json(path.name)
    decisions = (HERE / "decisions.tsv").read_text().splitlines()
    assert len(decisions) == len(set(decisions))
