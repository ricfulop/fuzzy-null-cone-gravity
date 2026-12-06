"""Mutation-sensitive exact checks for the D4 analytic control."""

from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

import pytest

from quadrupole_control import (
    covariance_component,
    aggregate_sufficient_statistics,
    conjugated_plus_mean_mutant,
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
    assert gate["status"] == "FROZEN_GEOMETRY_DIAGNOSTIC_CONTRACT"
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


def test_fixed_plane_grid_and_d4c_row_contract_are_pinned():
    gate = strict_json(HERE / "design_gate.json")
    validate_gate(gate)
    spec = gate["fixed_plane_observable"]
    assert spec["momentum_grid_dimensionless"] == [0, 0.25, 0.5, 1, 2, 4]
    assert spec["sidecar_layout"]["complex128_values_per_sample"] == 37
    assert "max(50, ceil(20*tau_max))" in spec["sidecar_layout"]["block_id"]
    assert "|w_i|<=1+1e-8" in spec["sidecar_layout"]["phase_weight_envelope_guard"]
    assert spec["operator_Q"].startswith("Q_ab(p) = W_ab(p) - delta_ab")


def test_mutated_momentum_grid_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["fixed_plane_observable"]["momentum_grid_dimensionless"][1] = 0.3
    with pytest.raises(ValueError, match="momentum grid changed"):
        validate_gate(mutated)


def test_mutated_prior_d4_headline_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["prior_D4_synthetic_controls"]["rank_one_isotropic_connected_C0"] = "1/10"
    with pytest.raises(ValueError, match="prior D4 control result changed"):
        validate_gate(mutated)


def test_mutated_phase_variance_bound_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["future_physical_graviton_gate"]["analytic_bound_for_current_Q"] = (
        "For nonzero z, |C(p)| <= |z|^-1 + |z|^-2."
    )
    with pytest.raises(ValueError, match="finite-sample pairwise identity changed"):
        validate_gate(mutated)


def test_mutated_necessary_signal_phase_ceiling_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["future_physical_graviton_gate"]["necessary_signal_phase_ceiling"] = (
        "If p^2 |C(p)|>=1, then |z|<=|p|."
    )
    with pytest.raises(ValueError, match="necessary phase ceiling changed"):
        validate_gate(mutated)


def test_mutated_zero_denominator_accumulator_control_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["fixed_plane_observable"]["zero_denominator_control"]["pooled_values"] = (
        "D=0, M=-1/2, tr(U_minus U_plus)=1/2, A=0."
    )
    with pytest.raises(ValueError, match="zero-denominator accumulator control changed"):
        validate_gate(mutated)


def test_mutated_phase_weight_envelope_guard_is_rejected():
    gate = strict_json(HERE / "design_gate.json")
    mutated = deepcopy(gate)
    mutated["fixed_plane_observable"]["sidecar_layout"]["phase_weight_envelope_guard"] = (
        "Phase rows may be used without a modulus check."
    )
    with pytest.raises(ValueError, match="phase-weight envelope guard changed"):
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


def test_pooled_complex_sufficient_statistics_give_exact_export_control():
    h = [[0j, 0j, 0j], [0j, 0j, 0j], [0j, 0j, 0j]]
    h[0][0] = 0.5
    h[1][1] = -0.5
    zero = [[0j for _ in range(3)] for _ in range(3)]
    plus = [[1j * h[i][j] for j in range(3)] for i in range(3)]
    minus = [[-1j * h[i][j] for j in range(3)] for i in range(3)]
    stats = aggregate_sufficient_statistics([(1, zero, zero), (1j, plus, minus)])
    assert stats["D"] == 1 + 1j
    assert stats["U_plus"][0][0] == -0.5
    assert stats["U_minus"][0][0] == 0.5
    assert stats["M"] == 0.5j
    assert abs(stats["C"] - 0.25) < 1e-15
    assert abs(conjugated_plus_mean_mutant(stats) - 0.25j) < 1e-15


def test_finite_sample_pairwise_identity_and_two_thirds_tight_case():
    q_values = []
    for axis in range(3):
        q = [[0j for _ in range(3)] for _ in range(3)]
        for diagonal in range(3):
            q[diagonal][diagonal] = (2.0 / 3.0) if diagonal == axis else (-1.0 / 3.0)
        q_values.append(q)

    for weights in ((1 + 0j, 1 + 0j, 1 + 0j), (1 + 0j, 1j, -1 + 0j)):
        samples = []
        for weight, q in zip(weights, q_values):
            q_minus = [[q[j][i].conjugate() for j in range(3)] for i in range(3)]
            samples.append((weight, q, q_minus))
        stats = aggregate_sufficient_statistics(samples)
        n = len(samples)
        z = sum(weights) / n
        assert abs(stats["D"]) > 0.0
        pairwise = 0j
        for i, (_, q_i, _) in enumerate(samples):
            for j, (_, q_j, _) in enumerate(samples):
                diff_norm_sq = sum(
                    abs(q_i[a][b] - q_j[a][b]) ** 2
                    for a in range(3)
                    for b in range(3)
                )
                pairwise += weights[i] * weights[j] * diff_norm_sq
        pairwise /= 2 * n * n
        assert abs(stats["A"] - pairwise) < 1e-14
        assert abs(z * z * stats["C"] - stats["A"]) < 1e-14
        assert abs(stats["A"]) <= 2.0 / 3.0 + 1e-14

    unweighted = aggregate_sufficient_statistics(
        [(1 + 0j, q, q) for q in q_values]
    )
    assert abs(unweighted["C"] - 2.0 / 3.0) < 1e-14


def test_zero_denominator_retains_division_free_A_and_null_C():
    h = [[0j, 0j, 0j], [0j, 0j, 0j], [0j, 0j, 0j]]
    h[0][0] = 0.5
    h[1][1] = -0.5
    zero = [[0j for _ in range(3)] for _ in range(3)]
    stats = aggregate_sufficient_statistics([(1, zero, zero), (-1, h, h)])
    assert stats["D"] == 0
    assert stats["M"] == -0.5
    assert sum(
        stats["U_minus"][i][j] * stats["U_plus"][j][i]
        for i in range(3)
        for j in range(3)
    ) == 0.5
    assert stats["A"] == -0.125
    assert stats["C"] is None


def test_phase_weight_tolerance_adjusts_the_accumulator_ceiling():
    q_values = []
    for axis in range(3):
        q = [[0j for _ in range(3)] for _ in range(3)]
        for diagonal in range(3):
            q[diagonal][diagonal] = (2.0 / 3.0) if diagonal == axis else (-1.0 / 3.0)
        q_values.append(q)
    tau = 1e-8
    weight = 1.0 + tau
    stats = aggregate_sufficient_statistics([(weight, q, q) for q in q_values])
    ceiling = (2.0 / 3.0) * (1.0 + tau) ** 2
    assert abs(stats["A"] - ceiling) < 1e-14
    assert abs(stats["A"]) <= ceiling + 1e-14


def test_pairwise_identity_handles_complex_symmetric_q_values():
    axes = []
    for axis in range(3):
        q = [[0j for _ in range(3)] for _ in range(3)]
        for diagonal in range(3):
            q[diagonal][diagonal] = (2.0 / 3.0) if diagonal == axis else (-1.0 / 3.0)
        axes.append(q)
    phases = (1 + 0j, 1j, -1j)
    q_values = [
        [[0.5 * phase * q[i][j] for j in range(3)] for i in range(3)]
        for phase, q in zip(phases, axes)
    ]
    weights = (1 + 0j, 1j, -1 + 0j)
    samples = []
    for weight, q in zip(weights, q_values):
        q_minus = [[q[j][i].conjugate() for j in range(3)] for i in range(3)]
        samples.append((weight, q, q_minus))
    stats = aggregate_sufficient_statistics(samples)

    pairwise = 0j
    for i, q_i in enumerate(q_values):
        for j, q_j in enumerate(q_values):
            diff_norm_sq = sum(
                abs(q_i[a][b] - q_j[a][b]) ** 2
                for a in range(3)
                for b in range(3)
            )
            pairwise += weights[i] * weights[j] * diff_norm_sq
    pairwise /= 2 * len(samples) ** 2
    z = stats["D"] / len(samples)
    assert any(q_values[1][i][i].imag != 0.0 for i in range(3))
    assert abs(stats["A"] - pairwise) < 1e-14
    assert abs(z * z * stats["C"] - stats["A"]) < 1e-14
    assert abs(stats["A"]) <= 2.0 / 3.0 + 1e-14
