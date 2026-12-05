import hashlib
import json
import math
import subprocess
import sys
from copy import deepcopy
from decimal import Decimal
from pathlib import Path

import pytest

from reproduce import (
    GATE,
    HANDOFF,
    build_handoff,
    classify,
    json_bytes,
    read_json,
    tail_ratios,
    verify_handoff,
)


@pytest.fixture(scope="session", autouse=True)
def remove_local_bytecode():
    yield
    here = Path(__file__).parent
    for path in here.rglob("*.pyc"):
        path.unlink()
    for path in sorted(here.rglob("__pycache__"), key=lambda p: len(p.parts), reverse=True):
        path.rmdir()


def test_frozen_gate_and_file_hygiene():
    assert hashlib.sha256(GATE.read_bytes()).hexdigest() == (
        "fac4c5fe554426b90d2f7338cc0090a4d18b3c72b832ab49210e6e41ecbba290"
    )
    banned = bytes([111, 114, 120])
    for path in GATE.parent.iterdir():
        if not path.is_file():
            continue
        raw = path.read_bytes()
        assert banned not in raw.lower(), path
        assert all(byte >= 32 and byte != 127 or byte in (9, 10) for byte in raw), path
        if path.suffix == ".json":
            json_bytes(read_json(path))
    rows = (GATE.parent / "decisions.tsv").read_text(encoding="utf-8").splitlines()[1:]
    assert len(rows) == len(set(rows))


def test_reachable_control_verdicts():
    assert build_handoff()["control_verdicts"] == {
        "yukawa_exclusion": "PUBLISHED_SINGLE_YUKAWA_EXCLUSION",
        "yukawa_boundary_overlap": "UNRESOLVED_BOX_STRADDLE",
        "weaker_coupling": "UNRESOLVED_BOX_STRADDLE",
        "outside_yukawa_window": "UNRESOLVED_BOX_STRADDLE",
        "circle_screen": "PUBLISHED_LEADING_MODE_EXCLUSION_ONLY",
        "circle_boundary": "NO_EXCLUSION_FROM_THIS_RULE",
        "full_tower": "TEMPLATE_CHECK_REQUIRED",
        "geometry_only": "TEMPLATE_CHECK_REQUIRED",
    }


def test_key_input_mutation_disables_control_exclusions():
    gate = read_json(GATE)
    inputs = gate["inputs"]
    controls = gate["controls"]
    for key, control, value in (
        ("lee_single_yukawa_unit_coupling_min_range_um", "yukawa_exclusion", 40),
        ("lee_toroidal_min_range_um", "circle_screen", 32),
    ):
        case = controls[control]
        assert classify(case, inputs).startswith("PUBLISHED_")
        mutated = {**inputs, key: value}
        assert classify(case, mutated) == "UNRESOLVED_BOX_STRADDLE"


@pytest.mark.parametrize(
    "gate_key,cutoff,range_um,expected",
    [
        ("lee_toroidal_min_range_um", 30.2, ["30.2", "30.2"], "NO_EXCLUSION_FROM_THIS_RULE"),
        ("lee_closest_separation_um", 52.1, ["52.1", "52.1"], "NO_EXCLUSION_FROM_THIS_RULE"),
        ("lee_toroidal_min_range_um", 30.2, ["30.2", "40"], "UNRESOLVED_BOX_STRADDLE"),
        ("lee_closest_separation_um", 52.1, ["40", "52.1"], "UNRESOLVED_BOX_STRADDLE"),
    ],
)
def test_circle_decimal_contact(gate_key, cutoff, range_um, expected):
    inputs = {**read_json(GATE)["inputs"], gate_key: cutoff}
    case = {"model": "flat_circle_first_shell", "range_um": list(map(Decimal, range_um))}
    assert classify(case, inputs) == expected


@pytest.mark.parametrize(
    "row",
    [
        {"model": "single_yukawa", "range_um": [40, 43]},
        {"model": "single_yukawa", "range_um": [43, 40], "alpha": [1, 1]},
        {"model": "single_yukawa", "range_um": [True, 43], "alpha": [1, 1]},
        {"model": "single_yukawa", "range_um": [40, float("inf")], "alpha": [1, 1]},
        {"model": "single_yukawa", "range_um": [40, 43], "alpha": [0, 1]},
        {"model": "flat_circle_first_shell", "range_um": [32, 37], "alpha": [1, 1]},
        {"model": "unmatched", "range_um": [32, 37]},
        {"model": []},
        [],
    ],
)
def test_malformed_inputs_fail_closed(row):
    with pytest.raises(ValueError):
        classify(row, read_json(GATE)["inputs"])


@pytest.mark.parametrize("raw", ['{"alpha": 1, "alpha": 2}', '{"alpha": NaN}'])
def test_json_reader_rejects_ambiguous_or_nonfinite_inputs(raw, tmp_path):
    path = tmp_path / "case.json"
    path.write_text(raw, encoding="utf-8")
    with pytest.raises(ValueError):
        read_json(path)


@pytest.mark.parametrize(
    "range_json,alpha_json,expected",
    [
        ("[50,100.0000000000000000001]", "[1,1]", "UNRESOLVED_BOX_STRADDLE"),
        ("[50,50]", "[0.999999999999999999999,1]", "UNRESOLVED_BOX_STRADDLE"),
        ("[38.60000000000000000001,50]", "[1,1]", "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"),
        ("[38.6,50]", "[1,1]", "UNRESOLVED_BOX_STRADDLE"),
        ("[50,100]", "[1,1]", "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"),
        ("[100,120]", "[1,1]", "UNRESOLVED_BOX_STRADDLE"),
        ("[38.6,120]", "[0.99,2]", "UNRESOLVED_BOX_STRADDLE"),
        ("[20,38.6]", "[1,1]", "NO_EXCLUSION_FROM_THIS_RULE"),
    ],
)
def test_cli_preserves_decimal_box_boundaries(range_json, alpha_json, expected, tmp_path):
    path = tmp_path / "case.json"
    path.write_text(
        f'{{"model":"single_yukawa","range_um":{range_json},"alpha":{alpha_json}}}',
        encoding="utf-8",
    )
    result = subprocess.run(
        [sys.executable, "-B", str(GATE.parent / "reproduce.py"), "--case", str(path)],
        capture_output=True,
        check=True,
    )
    assert json.loads(result.stdout) == {"verdict": expected}


def test_published_numbers_and_independent_tail_sum():
    handoff = build_handoff()
    assert handoff["schema_version"] == 4
    assert handoff["published_confidence_percent"] == 95
    assert handoff["single_yukawa"]["likelihood_convention"] == "abs_alpha"
    assert handoff["single_yukawa"]["construction"] == "gaussian_window_2sigma"
    assert handoff["single_yukawa"]["gaussian_window_coverage_percent"] == pytest.approx(
        95.4499736104, abs=1e-10, rel=0
    )
    assert handoff["flat_circle_first_shell"]["likelihood_convention"] == "other"
    assert handoff["flat_circle_first_shell"]["construction"] == (
        "published_toroidal_leading_mode_interpretation"
    )
    assert handoff["flat_circle_first_shell"]["likelihood_description"] == (
        "published_toroidal_leading_mode_interpretation"
    )
    for key in ("single_yukawa", "flat_circle_first_shell"):
        assert handoff[key]["candidate_alpha_sign_convention"] == "positive_is_attractive"
    assert handoff["flat_circle_first_shell"]["alpha"] == [8, 3]
    assert handoff["flat_circle_first_shell"]["mass_crossing_mev"] == pytest.approx(6.5775660133)
    assert handoff["single_yukawa"]["mass_crossing_mev"] == pytest.approx(5.1120979378)
    diagnostics = handoff["point_source_diagnostics"]
    assert diagnostics["separation_um"] == 52
    assert diagnostics["max_radius_um_for_target"] == pytest.approx(17.6991490839)
    assert diagnostics["max_arc_half_width_over_radius_for_alpha_at_least_one"] == pytest.approx(
        0.911738290968
    )
    assert handoff["vacuum_level_gate5_credit"] is False
    for sample in diagnostics["tail_ratios"]:
        x = diagnostics["separation_um"] / sample["radius_um"]
        potential_sum = sum(math.exp(-n * x) for n in range(2, 150))
        force_sum = sum((1 + n * x) * math.exp(-n * x) for n in range(2, 150))
        assert sample["potential_tail_over_first"] == pytest.approx(potential_sum / math.exp(-x))
        assert sample["radial_force_tail_over_first"] == pytest.approx(
            force_sum / ((1 + x) * math.exp(-x))
        )
    assert diagnostics["tail_ratios"][0]["radial_force_tail_over_first"] == pytest.approx(
        0.379922519718
    )
    radius = diagnostics["max_radius_um_for_target"]
    assert tail_ratios(52 / (radius - 0.001))[1] < 0.1 < tail_ratios(52 / (radius + 0.001))[1]


def terminal_paths(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from terminal_paths(child, (*path, key))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            yield from terminal_paths(child, (*path, index))
    else:
        yield path, value


def test_handoff_rejects_every_changed_scalar_and_shape(tmp_path):
    verify_handoff()
    original = read_json(HANDOFF)
    test_path = tmp_path / "changed.json"
    for path, value in terminal_paths(original):
        mutated = deepcopy(original)
        parent = mutated
        for key in path[:-1]:
            parent = parent[key]
        key = path[-1]
        parent[key] = f"{value} changed" if isinstance(value, str) else value + 1
        test_path.write_bytes(json_bytes(mutated))
        with pytest.raises(ValueError):
            verify_handoff(test_path)
    for mutated in ({**original, "extra": 1}, {}, {**original, "vacuum_level_gate5_credit": 0}):
        test_path.write_bytes(json_bytes(mutated))
        with pytest.raises(ValueError):
            verify_handoff(test_path)
