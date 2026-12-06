"""Tiny deterministic checks of the P12 and frozen-bias contracts."""

import json

import numpy as np
import pytest

import density


def test_circle_and_exact_weighted_bin_reconstruction():
    assert density._bin(complex(-1, 0.0), 4) == density._bin(complex(-1, -0.0), 4) == 0
    assert density._bin(np.exp(1j * (np.pi - 1e-8)), 4) == 3
    phases = np.exp(1j * np.array([-3.13, -0.2, 1.1, 3.13]))
    indices = np.array([density._bin(z, 4) for z in phases])
    bias = np.log([2., 1., 1., 3.])
    result = density._measure(phases, indices, 4, 0, bias, density.QUICK)
    exact = np.average(phases, weights=np.exp(bias[indices]))
    assert complex(*result["phase"]) == pytest.approx(exact)
    assert result["bin_center_shift"] <= result["bin_center_error_bound"]
    assert sum(result["phase_quenched_bin_masses"]) == pytest.approx(1.0)
    assert sum(m * complex(*z) for m, z in zip(result["phase_quenched_bin_masses"],
                                              result["conditional_bin_phases"])) == pytest.approx(exact)


def test_mh_includes_frozen_endpoint_bias_with_correct_sign(monkeypatch):
    initial = (np.zeros(1), None, -1 + 0j)
    endpoint = (np.ones(1), None, 1 + 0j)

    def path(model, state, *args):
        return (endpoint if state is initial else initial), 0., None, None

    class Random:
        def standard_normal(self, shape):
            return np.zeros(shape)

        def exponential(self):
            return 0.5

    monkeypatch.setattr(density, "_path", path)
    bias = np.array([0., 1.])
    bias.setflags(write=False)
    assert density._move(None, Random(), initial, bias, 1) == (initial, False, False)
    assert density._move(None, Random(), endpoint, bias, 1) == (initial, True, False)


def test_paired_paths_share_position_momentum_and_duration(monkeypatch):
    x = np.zeros((10, 24))
    calls = []
    monkeypatch.setattr(density, "_initial", lambda model, x: (x, None, 1 + 0j))

    def path(model, current, p, step, steps, monitor):
        calls.append((current, p, step, steps, monitor))
        if steps == 4:
            raise FloatingPointError
        return current, 0.0, 0.5, 0

    monkeypatch.setattr(density, "_path", path)
    result = density._paired(None, [x], np.random.default_rng(1), 1)
    assert result["jump_fractions"] == {"1": 0., "2": 0., "4": 1.}
    assert all(current is calls[0][0] and p is calls[0][1] and monitor
               for current, p, _, _, monitor in calls)
    assert [step * steps for _, _, step, steps, _ in calls] == [density.EPSILON] * 3
    assert [steps for _, _, _, steps, _ in calls] == [1, 2, 4]


def test_qualification_guards_production(monkeypatch):
    report = {"quick": False, "size": 5, "epsilon": density.EPSILON,
              "duration": density.EPSILON * density.BASE_STEPS,
              "threshold_rad": density.JUMP_ANGLE}
    for name in density.STARTS:
        report[name] = {"trajectories": 24, "jump_fractions": {"1": 0.8, "2": 0.0, "4": 0.0}}
    assert density._qualified(report)
    report["near-commuting"]["jump_fractions"]["2"] = 1 / 24
    assert not density._qualified(report)
    assert all(row["grade"] == "HOLD-P12" for row in density.run(qualification=report).values())
    def compare(n, budget, quick, exploratory):
        return {"grade": "EXPLORATORY" if exploratory else "QUALIFIED-PATH-PILOT",
                "density": {"complex_se": 0.01, "phase_modulus": 0.5}}

    monkeypatch.setattr(density, "_compare", compare)
    result = density.run(qualification=report, allow_exploratory=True)
    assert all(row["grade"] == "EXPLORATORY" for row in result.values())


def test_blocked_uncertainty_carries_replica_disagreement():
    rows = [{"phase": [value, 0.0], "within_replica_covariance_trace": 0.01,
             "cpu_s": 1., "wall_s": 1.} for value in [0., 0., 1., 1.]]
    pooled = density._pool(rows)
    assert pooled["between_replica_variance_of_mean"] == pytest.approx(1 / 12)
    assert pooled["complex_se"] == pytest.approx(np.sqrt(1 / 12))
    assert pooled["within_replica_variance_of_mean"] == pytest.approx(0.0025)


def test_real_kernel_one_short_path_per_mesh():
    pytest.importorskip("reference_model")
    report = density.refinement(quick=True)
    assert not density._qualified(report)
    for family in density.STARTS:
        row = report[family]
        assert row["trajectories"] == 1
        assert set(row["jump_fractions"]) == {"1", "2", "4"}
        assert all(len(trace) == 1 for trace in row["phase_path_maxima_rad"].values())
    json.dumps(report, allow_nan=False)


def test_smoke_density_runner_on_small_fake_kernel(monkeypatch):
    class Model:
        def __init__(self, n):
            self.n = n
            self.d = n**2 - 1

        def evaluate(self, x):
            return 0., x, x

        def phase(self, matrix):
            return np.exp(1j * matrix[0, 0])

    def path(model, state, p, step, steps):
        x = state[0] + p * step * steps
        return density._initial(model, x), 0., None, None

    monkeypatch.setattr(density, "_model", Model)
    monkeypatch.setattr(density, "_path", path)
    result = density.run(quick=True)
    assert list(result) == ["4", "5"]
    for row in result.values():
        assert row["grade"] == "EXPLORATORY"
        assert row["held_out"] and row["replicas"] == 2 and not row["mixing_pass"]
        assert all(sum(r["training_visits"]) == density.QUICK.train for r in row["density"]["rows"])
        assert len(row["ordinary_reweighting"]["rows"]) == 2
    json.dumps(result, allow_nan=False)
