"""Mutation-sensitive exact checks for the D4 analytic control."""

from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

import pytest

from quadrupole_control import (
    covariance_component,
    isotropic_covariance_coefficient,
    planted_anisotropy,
    projector_product,
    projector_trace,
    stf_projector,
    validate_gate,
)


HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode_after_session():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), reverse=True):
        path.rmdir()


def strict_json(path: Path):
    def reject_constant(value):
        raise ValueError(f"non-RFC-8259 constant: {value}")

    def reject_duplicate_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"duplicate JSON key: {key}")
            result[key] = value
        return result

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=reject_constant,
        object_pairs_hook=reject_duplicate_keys,
    )


def test_frozen_json_is_strict_and_control_is_pinned():
    gate = strict_json(HERE / "design_gate.json")
    assert gate["status"] == "FROZEN_DESIGN_ONLY"
    assert gate["resources"]["runs"] == 0
    assert gate["resources"]["remote_spend_usd"] == 0
    validate_gate(gate)


def test_formal_file_is_pure_init_and_sorry_free():
    source = (HERE / "spin2_projector.lean").read_text(encoding="utf-8")
    assert source.startswith("import Init\n")
    assert "sorry" not in source
    assert "import Mathlib" not in source


def test_mutated_covariance_input_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["analytic_isotropic_control"]["exact_covariance"] = (
        "E[q_ij q_kl] = 2/[3d(3d+2)] P2_ij,kl."
    )
    with pytest.raises(ValueError, match="normalization changed"):
        validate_gate(mutated)


def test_mutated_serialized_headline_coefficient_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["analytic_isotropic_control"]["coefficient_examples"]["SU4"] = "1/70"
    with pytest.raises(ValueError, match="coefficients changed"):
        validate_gate(mutated)


def test_mutated_zero_mode_claim_cannot_pass():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["zero_momentum_diagnostic"]["zero_momentum_can_pass_propagation"] = True
    with pytest.raises(ValueError, match="cannot pass"):
        validate_gate(mutated)


def test_stf_projector_has_rank_five_and_is_idempotent():
    assert projector_trace() == 5
    for i in range(3):
        for j in range(3):
            for k in range(3):
                for ell in range(3):
                    assert projector_product(i, j, k, ell) == stf_projector(i, j, k, ell)


def test_isotropic_covariance_is_exact_and_equal_in_all_five_components():
    assert isotropic_covariance_coefficient(2) == Fraction(2, 33)
    assert isotropic_covariance_coefficient(3) == Fraction(1, 39)
    assert isotropic_covariance_coefficient(4) == Fraction(2, 141)
    assert covariance_component(3) == Fraction(1, 39)


def test_planted_diagonal_anisotropy_control():
    assert planted_anisotropy((Fraction(2), Fraction(1), Fraction(0))) == (
        Fraction(1), Fraction(0), Fraction(-1)
    )
