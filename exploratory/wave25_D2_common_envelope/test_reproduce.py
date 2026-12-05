import hashlib
import json
import math
from fractions import Fraction

import pytest

from reproduce import (
    HERE, acceptance, alias_control, calibrated_control, first_resolving_budget,
    no_json_constant, one_sided_upper, paired_decision, paired_rows,
)

EPSILON = Fraction(1, 162755)
MEAN_COSINE = math.sin(math.pi / 8) / (math.pi / 8)


def test_calibrated_control_and_budget_mutation():
    report = calibrated_control(float(EPSILON), MEAN_COSINE, 125000, 1.0)
    assert report["error_given_plus"] == pytest.approx(0.0384185037083)
    assert report["error_given_minus"] == pytest.approx(0.0481745054153)
    assert report["passed"]
    assert not calibrated_control(float(EPSILON), MEAN_COSINE, 62500, 1.0)["passed"]


def test_unknown_normalization_alias_and_mirror():
    report = alias_control(EPSILON, MEAN_COSINE, Fraction(1))
    scale = report["plus_scale"]
    assert 0 < scale < 1
    assert report["exact_alias"]
    assert report["float_absolute_gap"] < 1e-15
    plus_other_window = acceptance(float(EPSILON), -MEAN_COSINE, 1, scale)
    minus_other_window = acceptance(float(EPSILON), -MEAN_COSINE, -1, 1.0)
    assert plus_other_window < minus_other_window


def test_ties_use_fair_bit_separately():
    class FixedBit:
        def __init__(self, bit):
            self.bit = bit

        def getrandbits(self, width):
            assert width == 1
            return self.bit
    assert paired_decision(5, 5, FixedBit(1)) == 1
    assert paired_decision(5, 5, FixedBit(0)) == -1
    assert paired_decision(4, 3, None) == 1
    assert paired_decision(3, 4, None) == -1


def test_family_bound_and_budget_gate_reject_a_broken_row():
    base = one_sided_upper(20, 8192, 0.99, 40)
    assert base == pytest.approx(20 / 8192 + math.sqrt(math.log(4000) / 16384))
    gate = {"proposals_per_window": [10], "scales": ["1", "9/10"]}
    rows = [{"proposals_per_window": 10, "scale": scale, "true_sign": sign, "error_upper": base}
            for scale in gate["scales"] for sign in (-1, 1)]
    assert first_resolving_budget(rows, gate) == 20
    assert first_resolving_budget(rows[:-1], gate) is None
    rows[-1]["error_upper"] = 0.0500001
    assert first_resolving_budget(rows, gate) is None


def test_small_mirrored_fixture_has_both_signs_and_reproducible_counts():
    gate = {"proposals_per_window": [16], "scales": ["1", "9/10"],
            "replications_per_sign_and_setting": 32, "seed": 3, "simultaneous_confidence": 0.99}
    first = list(paired_rows(gate, float(EPSILON), MEAN_COSINE))
    assert first == list(paired_rows(gate, float(EPSILON), MEAN_COSINE))
    assert {(row["scale"], row["true_sign"]) for row in first} == {
        ("1", -1), ("1", 1), ("9/10", -1), ("9/10", 1),
    }
    assert all(row["error_rate"] == row["error_count"] / 32 for row in first)


def test_frozen_gate_and_file_hygiene():
    digest = hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest()
    assert digest == "32f186d23a8c63c6124abafbe331fe992ae1c689f402d41ea06c1d4f9b2876ed"
    gate = json.loads((HERE / "design_gate.json").read_text(), parse_constant=no_json_constant)
    sweep = gate["mirrored_window_control"]
    assert 2 * len(sweep["scales"]) * len(sweep["proposals_per_window"]) == 40
    prohibited = bytes((111, 114, 120))
    for file in HERE.iterdir():
        if file.is_file():
            data = file.read_bytes()
            assert prohibited not in data.lower(), file.name
            assert all(byte >= 32 or byte in (9, 10, 13) for byte in data), file.name
