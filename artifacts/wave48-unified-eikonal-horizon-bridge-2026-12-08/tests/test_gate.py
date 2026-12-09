"""Controls for evidence-bound acceptance logic. Synthetic data are test fixtures."""
from copy import deepcopy
import importlib.util
from pathlib import Path

import pytest


spec = importlib.util.spec_from_file_location("wave48_verdict", Path(__file__).resolve().parents[1] / "verdict.py")
verdict = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verdict)


@pytest.fixture
def evidence():
    u1, u2 = verdict.DESIGN["u1"], verdict.DESIGN["u2"]
    a, b = u1["alpha_range"]
    e, f = u1["energy_range_reduced_planck"]
    grid = dict(size=10000, near_horizon=36, alpha_min=a, alpha_max=b, energy_min=e,
                energy_max=f, min_b_over_rs=1, max_b_over_rs=10, channels=u1["channels"],
                block_size=3, min_delay_by_mode=[0.1]*13, min_delay_minus_fd_error=0.09,
                max_singular_excess_by_mode=[0.0]*13, min_absorption_scaled=0.0)
    boundaries = [dict(alpha=a, points=36, phase_gap_scaled=0.001,
                       one_sided_slope_gap_scaled=0.001) for a in u1["boundary_alphas"]]
    anchor = dict(two_j=104, alpha=32, born_min=-1e-4, born_quadrature_error=1e-6,
                  b_over_rs=20, eikonal_max_singular_excess=0.0, phase_matching_error=0.0)
    eikonal = dict(grid=grid, boundary=boundaries, spin_anchor=anchor,
                   control=dict(frequency_step=1e-5, original_delay=0.1, injected_delay=-0.1),
                   quadrature_errors=[0.0001], pm_scaled_errors=[0.0]*3)
    horizon = dict(minimum_area=836340,
                   compression=[dict(area=a, single_pairs=15, two_pairs=15,
                                     single_ir_columns=9, two_ir_columns=25, single_ir=1e-10,
                                     two_ir=1e-9, ir_hermiticity=1e-12, hopf_closure=1e-10,
                                     exchange_unitarity=1e-10) for a in u2["high_areas"]],
                   dense_comparison=[dict(area=a, error=0.0, observables=30) for a in u2["small_area_controls"]],
                   counting=[dict(area=2**k, alpha_dyadic_gap=0.01) for k in range(19, 27)])
    units = {u: dict(status="ADMISSIBLE", c_hh=0, c_R2=0, min_margin=0.1) for u in u1["eft_units"]}
    eft = dict(sha256=u1["bounds_sha256"], rungs=[dict(units=deepcopy(units)) for _ in range(2)])
    return eikonal, horizon, eft


def test_complete_evidence(evidence):
    assert verdict.evaluate(*evidence)["verdict"] == "FINITE_GRID_BRIDGE_PASSED"


@pytest.mark.parametrize(("index", "path", "value", "flag"), [
    (0, ("grid", "size"), 9999, "grid"),
    (0, ("grid", "min_delay_by_mode", 12), -0.1, "causal_delay"),
    (0, ("grid", "min_delay_minus_fd_error"), 0, "causal_delay"),
    (0, ("grid", "max_singular_excess_by_mode", 1), 1e-8, "contraction"),
    (0, ("boundary", 1, "phase_gap_scaled"), 0.03, "c1_boundaries"),
    (0, ("quadrature_errors",), [], "quadrature"),
    (0, ("spin_anchor", "born_min"), -1e-7, "spin_overlap"),
    (0, ("pm_scaled_errors", 2), 1.0, "pm_matching"),
    (0, ("control", "injected_delay"), 0.1, "mixed_curvature_negative_control"),
    (1, ("compression",), [], "ir_subdominance"),
    (1, ("compression", 1, "two_pairs"), 0, "horizon_coverage"),
    (1, ("dense_comparison", 2, "error"), 0.01, "dense_validation"),
    (1, ("compression", 2, "exchange_unitarity"), 1e-5, "hopf_exchange"),
    (1, ("compression", 2, "ir_hermiticity"), 1e-6, "ir_hermiticity"),
    (1, ("counting", 7, "alpha_dyadic_gap"), 0.1, "finite_entropy_exponent"),
    (2, ("rungs", 0, "units", "physical_GeV", "c_R2"), 1e-40, "live_amd01"),
])
def test_gate_detects_failure(evidence, index, path, value, flag):
    source = evidence[index]
    for key in path[:-1]:
        source = source[key]
    source[path[-1]] = value
    assert flag in verdict.evaluate(*evidence)["failed"]
