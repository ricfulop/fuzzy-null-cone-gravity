"""Regression controls for the committed kernel fixtures and vector algebra."""
import json
from pathlib import Path

import numpy as np
import pytest

from kernel_vector import Backend, VectorModel, fixed_cases, pf_batch, pf_batched_elimination
from reference_model import Model

FIXTURES = json.loads(Path(__file__).with_name("kernel_fixtures.json").read_text())


@pytest.mark.parametrize("size", [4, 5])
def test_archived_fp64(size):
    ancestral = Model(size)
    backend = Backend("numpy", 64)
    rows = fixed_cases(VectorModel(ancestral, backend), ancestral, FIXTURES[str(size)])
    assert len(rows) == (9 if size == 4 else 5)
    assert max(row["max_scaled_residual"] for row in rows) <= 1e-12
    assert max(row["logpf_absolute"] for row in rows) <= 1e-12


@pytest.mark.parametrize("size", [4, 5])
def test_fp32_is_actually_lower_precision(size):
    ancestral = Model(size)
    backend = Backend("numpy", 32)
    model = VectorModel(ancestral, backend)
    x = backend.array(np.array([FIXTURES[str(size)][0]["coords"]]), backend.real)
    matrix, action, _, _, _ = model.evaluate(x)
    assert matrix.dtype == np.complex64 and action.dtype == np.float32
    rows = fixed_cases(model, ancestral, FIXTURES[str(size)])
    assert 1e-8 < max(row["max_scaled_residual"] for row in rows) < 1e-3


def test_pivot_parity_and_complex_square():
    matrix = np.array([[0, 1j, 2, 4], [-1j, 0, 3, 2j], [-2, -3, 0, 7],
                       [-4, -2j, -7, 0]], dtype=complex)
    swapped = matrix[np.ix_([1, 0, 2, 3], [1, 0, 2, 3])]
    phase, logabs = pf_batch(np.stack([matrix, swapped]), Backend("numpy", 64))
    pf = phase * np.exp(logabs)
    assert np.allclose(pf, [12+3j, -12-3j], rtol=0, atol=1e-13)
    assert np.allclose(pf**2, np.linalg.det(matrix))


@pytest.mark.parametrize("size", [4, 10, 40])
def test_gpu_pivot_algebra_on_numpy_arrays(size):
    rng = np.random.default_rng(2625)
    raw = rng.normal(size=(5, size, size)) + 1j * rng.normal(size=(5, size, size))
    matrices = raw - raw.swapaxes(-1, -2)
    backend = Backend("numpy", 64)
    phase, logabs = pf_batched_elimination(matrices, backend)
    cpu_phase, cpu_logabs = pf_batch(matrices, backend)
    np.testing.assert_allclose(phase, cpu_phase, rtol=0, atol=1e-12)
    np.testing.assert_allclose(logabs, cpu_logabs, rtol=0, atol=1e-12)
