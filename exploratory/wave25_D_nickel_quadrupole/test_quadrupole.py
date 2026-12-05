from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json

import numpy as np
import pytest

from reproduce import (
    DIRECTORY, classify, connected, handoff, measure_controls, quadrupole,
    rank_one_configuration,
)


FREEZE_HASH = "c44bfea47676e8ece2ef990d10b08854cb37c20ea960ad7e0b08f627591b8100"


def strict_json(text):
    def unique_keys(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            raise ValueError("duplicate JSON key")
        return result

    def reject_constant(value):
        raise ValueError(f"non-JSON constant {value}")

    return json.loads(text, object_pairs_hook=unique_keys, parse_constant=reject_constant)


def independent_predictions():
    moment = Fraction(3 * (3 + 2), 10 * (10 + 2))
    shape = Fraction(2, 3) * Fraction(3, 5)**4
    # At the frozen phase pi/2, spectrum A contributes zero. Spectrum B
    # contributes 2*4^2 from the two eigenvalues whose cosine equals one.
    spectral_coefficient = Fraction(2 * 4**2, 2 * 5**2)
    return {
        "isotropic_zero_momentum_connected": str(Fraction(2, 3) * moment),
        "paired_zero_momentum_squared": str(shape),
        "paired_zero_momentum_equality_residual": "0",
        "paired_a_finite_momentum_squared": "0",
        "paired_b_finite_momentum_squared": str(shape * spectral_coefficient**2),
        "paired_finite_momentum_connected": str(shape * spectral_coefficient**2 / 4),
    }


def check_serialized_handoff(candidate):
    assert candidate == {
        "schema": 1,
        "design_gate_sha256": FREEZE_HASH,
        "synthetic_verdict": "SYNTHETIC-PASS",
        "physics_verdict": "HOLD",
        "control_values_exact": independent_predictions(),
        "transverse_representation_dimension": 5,
        "su2_extent_rank_ceiling": 3,
        "sampled_ikkt_configurations": 0,
        "launched_jobs": 0,
    }
    assert type(candidate["schema"]) is int
    for field in ("transverse_representation_dimension", "su2_extent_rank_ceiling",
                  "sampled_ikkt_configurations", "launched_jobs"):
        assert type(candidate[field]) is int


def test_reproduce_matches_independent_rational_calculation():
    assert classify(measure_controls(), independent_predictions(), 1e-12) == "SYNTHETIC-PASS"
    serialized = strict_json((DIRECTORY / "handoff.json").read_text())
    check_serialized_handoff(serialized)
    assert handoff() == serialized


def test_original_freeze_result_is_retained_and_reproducible():
    original = strict_json((DIRECTORY / "first_evaluation.json").read_text())
    assert original["design_gate_sha256"] == "eed10ed7e61a6c37d9cdb17eaf703460e9d11ad56342ecf4f915f203bcb94351"
    assert original["synthetic_verdict"] == "SYNTHETIC-HOLD"
    assert classify(measure_controls(), original["control_values_exact"], 1e-12) == "SYNTHETIC-HOLD"


def test_changed_momentum_insertion_breaks_finite_momentum_gate():
    direction = [3 / 5, 0, 0, 4 / 5] + [0] * 6
    bad_tensor = quadrupole(rank_one_configuration(direction, (-4, -3, 3, 4)), 0)
    measured = measure_controls()
    measured["paired_b_finite_momentum_squared"] = np.vdot(bad_tensor, bad_tensor)
    assert classify(measured, independent_predictions(), 1e-12) == "SYNTHETIC-HOLD"


def test_every_handoff_field_is_tamper_checked():
    frozen = strict_json((DIRECTORY / "handoff.json").read_text())
    for field in frozen:
        changed = deepcopy(frozen)
        changed[field] = None
        with pytest.raises(AssertionError):
            check_serialized_handoff(changed)
    for field in frozen["control_values_exact"]:
        changed = deepcopy(frozen)
        changed["control_values_exact"][field] = "99"
        with pytest.raises(AssertionError):
            check_serialized_handoff(changed)


def test_same_complex_weights_used_for_both_momenta():
    # The exact two-point covariance for weights 1/(1+i), i/(1+i)
    # is 1/2 times the squared difference between the two samples.
    sample = np.diag([1j, -1j, 0])
    value = connected([np.zeros((3, 3)), sample], [.5, .5], [1, 1j])
    assert value == pytest.approx(1 + 0j)
    with pytest.raises(ValueError, match="phase denominator"):
        connected([sample, sample], [.5, .5], [1, -1])


def test_noncommuting_gauge_covariance_tensor_projection_and_extent_bound():
    matrices = np.zeros((10, 2, 2), dtype=complex)
    matrices[0] = [[1, 0], [0, -1]]
    matrices[1] = [[0, 3], [3, 0]]
    matrices[3] = [[0, -2j], [2j, 0]]
    unitary = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
    value = quadrupole(matrices, .7)
    assert np.trace(value) == pytest.approx(0)
    assert value.T == pytest.approx(value)
    assert quadrupole(matrices, -.7) == pytest.approx(value.conj().T)
    assert quadrupole(unitary @ matrices @ unitary.conj().T, .7) == pytest.approx(value)
    assert np.linalg.norm(value) <= 1


@pytest.mark.parametrize("momentum", [True, False, np.bool_(True), np.array(False)])
def test_boolean_momentum_is_rejected(momentum):
    matrices = rank_one_configuration(np.eye(10)[0], (-1, 1))
    with pytest.raises(ValueError, match="non-Boolean"):
        quadrupole(matrices, momentum)


@pytest.mark.parametrize("invalid", ['{"a": 1, "a": 2}', '{"a": NaN}', '{"a": Infinity}'])
def test_json_rejects_invalid_handoff(invalid):
    with pytest.raises(ValueError):
        strict_json(invalid)


def test_hygiene():
    gate = DIRECTORY / "design_gate.json"
    assert sha256(gate.read_bytes()).hexdigest() == FREEZE_HASH
    strict_json(gate.read_text())
    banned = "".join(map(chr, (111, 114, 120)))
    for path in DIRECTORY.iterdir():
        if path.is_file() and path.suffix in {".md", ".json", ".py", ".tsv"}:
            assert banned not in path.read_text().lower()
        assert path.suffix not in {".png", ".pdf", ".svg"}
    rows = (DIRECTORY / "decisions.tsv").read_text().splitlines()[1:]
    assert len(set(rows)) == len(rows)
    assert len({row.split("\t")[0] for row in rows}) == len(rows)
    assert (DIRECTORY / "report.md").read_text().rstrip().split("\n## ")[-1].startswith("Honest Open Limits\n")
