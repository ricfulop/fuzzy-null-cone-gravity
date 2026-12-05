"""Tests for the D4c sidecar: per-row quadrupole data and block aggregation.

Run from this folder with:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 \
    python3 -m pytest -p no:cacheprovider -W error -v
"""
import glob
import os
import shutil
import sys

import numpy as np
import pytest
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "vendor"))

import sidecar as sc  # noqa: E402
from kernel.model import generators  # noqa: E402  (vendored, pinned)

BANNED = chr(111) + chr(114) + chr(120)
N = 5
BASIS = generators(N)
D = BASIS.shape[0]


@pytest.fixture(scope="session", autouse=True)
def _teardown_pycache():
    yield
    for root, dirs, files in os.walk(HERE):
        for name in files:
            if name.endswith(".pyc"):
                os.remove(os.path.join(root, name))
        for name in dirs:
            if name == "__pycache__":
                shutil.rmtree(os.path.join(root, name), ignore_errors=True)


def random_x(seed):
    return np.random.default_rng(seed).normal(0, 0.45, (10, D))


def dense_w(x, p):
    """Dense reference: exp(i p X_3) by matrix exponential, anticommutators written out."""
    big_x, _ = sc.normalized_matrices(x, BASIS)
    unitary = expm(1j * p * big_x[3])
    w = np.zeros((3, 3), dtype=complex)
    for a in range(3):
        for b in range(3):
            w[a, b] = np.trace(unitary @ (big_x[a] @ big_x[b] + big_x[b] @ big_x[a])) / 10.0
    return w - np.eye(3) * (np.trace(w) / 3.0)


def test_row_length_and_binary_size():
    assert sc.ROW_LENGTH == 37
    assert sc.ROW_LENGTH * 16 == 592


def test_basis_is_orthonormal_under_trace():
    gram = np.einsum("aij,bji->ab", BASIS, BASIS)
    assert np.max(np.abs(gram - np.eye(D))) < 1e-12


def test_radius_identity_uses_orthonormal_basis():
    x = random_x(1)
    big_x, radius = sc.normalized_matrices(x, BASIS)
    traces = np.einsum("mij,mji->m", big_x * radius, big_x * radius).real
    assert pytest.approx(np.sum(traces) / 5.0, rel=1e-12) == radius**2
    assert pytest.approx(np.sum(x * x) / 5.0, rel=1e-12) == radius**2


def test_sidecar_row_matches_dense_expm_at_every_momentum():
    x = random_x(2)
    phase = np.exp(0.3j)
    row = sc.sidecar_row(x, BASIS, phase)
    assert row.shape == (37,)
    assert row[0] == pytest.approx(phase)
    _, q = sc.unpack(row[None, :])
    for k, p in enumerate(sc.GRID):
        assert np.max(np.abs(q[0, k] - dense_w(x, p))) < 1e-10, p


def test_q_is_complex_symmetric_and_minus_p_is_conjugate():
    x = random_x(3)
    _, q = sc.unpack(sc.sidecar_row(x, BASIS, 1.0)[None, :])
    assert np.max(np.abs(q[0, 3] - q[0, 3].T)) < 1e-14
    q_minus = dense_w(x, -0.5)
    q_plus = dense_w(x, 0.5)
    assert np.max(np.abs(q_minus - np.conj(q_plus))) < 1e-10


def test_nickel_control_gives_pooled_C_one_quarter():
    first, second, h = sc.control_rows()
    out = sc.aggregate(np.vstack([first, second]))
    entry = next(m for m in out["per_momentum"] if m["p"] == 0.25)
    assert out["D"] == pytest.approx(1 + 1j, abs=1e-14)
    assert np.max(np.abs(entry["U_plus"] + h)) < 1e-14
    assert np.max(np.abs(entry["U_minus"] - h)) < 1e-14
    assert entry["M"] == pytest.approx(0.5j, abs=1e-14)
    assert entry["C"] == pytest.approx(0.25 + 0j, abs=1e-14)


def test_aggregation_is_invariant_under_row_order():
    rows = np.vstack([sc.sidecar_row(random_x(s), BASIS, np.exp(0.1j * s)) for s in range(6)])
    forward = sc.aggregate(rows)
    backward = sc.aggregate(rows[::-1])
    for a, b in zip(forward["per_momentum"], backward["per_momentum"]):
        assert abs(a["C"] - b["C"]) < 1e-12


def test_mutation_wrong_momentum_grid_is_detected(monkeypatch):
    x = random_x(4)
    monkeypatch.setattr(sc, "GRID", (0.0, 0.3, 0.5, 1.0, 2.0, 4.0))
    row = sc.sidecar_row(x, BASIS, 1.0)
    _, q = sc.unpack(row[None, :])
    assert np.max(np.abs(q[0, 1] - dense_w(x, 0.25))) > 1e-6


def test_mutation_missing_conjugation_breaks_the_control():
    first, second, h = sc.control_rows()
    rows = np.vstack([first, second])
    phase, q_plus = sc.unpack(rows)
    q_wrong = q_plus                               # Q(-p) taken equal to Q(p), no dagger
    u_plus = np.einsum("i,iab->ab", phase, q_plus[:, 1])
    u_minus = np.einsum("i,iab->ab", phase, q_wrong[:, 1])
    d = np.sum(phase)
    m = np.sum(phase * np.einsum("iab,iba->i", q_wrong[:, 1], q_plus[:, 1]))
    c = m / d - np.trace(u_minus @ u_plus) / d**2
    assert abs(c - 0.25) > 1e-3


def test_no_banned_token_in_lane_files():
    hits = []
    for path in glob.glob(os.path.join(HERE, "**", "*"), recursive=True):
        if os.path.isfile(path) and not path.endswith(".pyc"):
            with open(path, "rb") as handle:
                if BANNED in handle.read().decode("utf-8", errors="ignore").lower():
                    hits.append(path)
    assert hits == []
