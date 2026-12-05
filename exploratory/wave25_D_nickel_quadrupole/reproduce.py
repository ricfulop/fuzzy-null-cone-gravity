"""Evaluate the frozen quadrupole controls without using IKKT chain data."""

from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np


DIRECTORY = Path(__file__).resolve().parent


def quadrupole(matrices, momentum):
    """Use the fixed four-plane and a real Euclidean momentum on axis 3."""
    matrices = np.asarray(matrices, dtype=np.complex128)
    if matrices.ndim != 3 or matrices.shape[0] != 10:
        raise ValueError("expected ten square matrices")
    _, size, columns = matrices.shape
    if size < 2 or columns != size or not np.isfinite(matrices).all():
        raise ValueError("expected finite square matrices of size at least two")
    if not np.allclose(matrices, matrices.conj().swapaxes(1, 2), rtol=0, atol=1e-12):
        raise ValueError("matrices must be Hermitian")
    if not np.allclose(np.trace(matrices, axis1=1, axis2=2), 0, rtol=0, atol=1e-12):
        raise ValueError("matrices must be traceless")
    if np.asarray(momentum).dtype.kind == "b" or not np.isrealobj(momentum) or not np.isfinite(momentum):
        raise ValueError("momentum must be finite, real and non-Boolean")
    extent = np.linalg.norm(matrices.ravel()) / np.sqrt(size)
    if not np.isfinite(extent) or extent == 0:
        raise ValueError("configuration has no finite, nonzero extent")

    normalized = matrices / extent
    eigenvalues, eigenvectors = np.linalg.eigh(normalized[3])
    phase = (eigenvectors * np.exp(1j * momentum * eigenvalues)) @ eigenvectors.conj().T
    tensor = np.empty((3, 3), dtype=np.complex128)
    for a in range(3):
        for b in range(a, 3):
            insertion = normalized[a] @ normalized[b] + normalized[b] @ normalized[a]
            tensor[a, b] = tensor[b, a] = np.trace(phase @ insertion) / (2 * size)
    return tensor - np.eye(3) * (np.trace(tensor) / 3)


def connected(quadrupoles, probabilities, phases=None):
    """Contract the connected p,-p covariance with a common phase denominator."""
    quadrupoles = np.asarray(quadrupoles, dtype=np.complex128)
    probabilities = np.asarray(probabilities, dtype=float)
    phases = np.ones_like(probabilities) if phases is None else np.asarray(phases)
    if quadrupoles.shape != (probabilities.size, 3, 3) or phases.shape != probabilities.shape:
        raise ValueError("incompatible quadrupoles, probabilities or phases")
    if (
        probabilities.ndim != 1 or not np.isfinite(quadrupoles).all()
        or (probabilities < 0).any() or not np.isclose(probabilities.sum(), 1)
        or not np.allclose(np.abs(phases), 1, rtol=0, atol=1e-12)
    ):
        raise ValueError("invalid quadrupoles, probabilities or phases")
    weights = probabilities * phases
    denominator = weights.sum()
    if abs(denominator) <= np.finfo(float).eps:
        raise ValueError("unresolved phase denominator")
    weights = weights / denominator
    minus = quadrupoles.conj().swapaxes(1, 2)
    plus_mean = np.einsum("s,sab->ab", weights, quadrupoles)
    minus_mean = np.einsum("s,sab->ab", weights, minus)
    return (
        np.einsum("s,sab,sba->", weights, minus, quadrupoles)
        - np.trace(minus_mean @ plus_mean)
    )


def rank_one_configuration(direction, eigenvalues):
    return np.asarray(direction)[:, None, None] * np.diag(eigenvalues)


def measure_controls():
    axis_directions = list(np.eye(10))
    # Only the first three coordinates enter the zero-momentum control.
    cube_directions = [
        np.asarray(signs + (1,) * 7) / np.sqrt(10)
        for signs in product((-1, 1), repeat=3)
    ]
    isotropic = [
        quadrupole(rank_one_configuration(direction, (-1, 1)), 0)
        for direction in axis_directions + cube_directions
    ]
    momentum = 5 * np.pi * np.sqrt(25 / 2) / 8
    direction = [3 / 5, 0, 0, 4 / 5] + [0] * 6
    configuration_a = rank_one_configuration(direction, (-5, 0, 0, 5))
    configuration_b = rank_one_configuration(direction, (-4, -3, 3, 4))
    pair_zero_a = quadrupole(configuration_a, 0)
    pair_zero_b = quadrupole(configuration_b, 0)
    pair_a = quadrupole(configuration_a, momentum)
    pair_b = quadrupole(configuration_b, momentum)
    return {
        "isotropic_zero_momentum_connected": connected(isotropic, [1 / 60] * 10 + [5 / 48] * 8),
        "paired_zero_momentum_squared": np.vdot(pair_zero_a, pair_zero_a),
        "paired_zero_momentum_equality_residual": np.linalg.norm(pair_zero_a - pair_zero_b),
        "paired_a_finite_momentum_squared": np.vdot(pair_a, pair_a),
        "paired_b_finite_momentum_squared": np.vdot(pair_b, pair_b),
        "paired_finite_momentum_connected": connected([pair_a, pair_b], [1 / 2, 1 / 2]),
    }


def classify(measured, expected, tolerance):
    if measured.keys() != expected.keys():
        return "SYNTHETIC-HOLD"
    for key, target in expected.items():
        value = measured[key]
        if not np.isfinite(value) or abs(value - float(Fraction(target))) > tolerance:
            return "SYNTHETIC-HOLD"
    return "SYNTHETIC-PASS"


def handoff():
    gate_bytes = (DIRECTORY / "design_gate.json").read_bytes()
    gate = json.loads(gate_bytes)
    expected = {
        key: target for key, target in gate["expected"].items()
        if isinstance(target, str)
    }
    expected["paired_zero_momentum_equality_residual"] = "0"
    return {
        "schema": gate["schema"],
        "design_gate_sha256": sha256(gate_bytes).hexdigest(),
        "synthetic_verdict": classify(measure_controls(), expected, gate["tolerance_absolute"]),
        "physics_verdict": "HOLD",
        "control_values_exact": expected,
        "transverse_representation_dimension": 3 * (3 + 1) // 2 - 1,
        "su2_extent_rank_ceiling": min(10, 2**2 - 1),
        "sampled_ikkt_configurations": 0,
        "launched_jobs": 0,
    }


if __name__ == "__main__":
    result = handoff()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(result["synthetic_verdict"] != "SYNTHETIC-PASS")
