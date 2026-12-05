"""Unit, cross-check, and mutation tests for Task 1 kernel, dual Pfaffians, and D4/D5 exporters."""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import pytest

from exporters import (
    D5PhaseBinAccumulator,
    verify_nickel_commuting_pair_control,
    verify_nickel_control_65,
)
from kernel import MasslessIKKTKernel
from pfaffian import (
    pfaffian_householder_log_unit,
    pfaffian_parlett_reid_log_unit,
    slogdet_consistency,
)
from verify_kernel import check_clifford_algebra

HERE = Path(__file__).resolve().parent


def test_clifford_10d_exact() -> None:
    res = check_clifford_algebra()
    assert res["passed"] is True
    assert res["max_clifford_err"] < 1e-14
    assert res["max_symmetry_err"] < 1e-14


@pytest.mark.parametrize("N", [2, 3, 4, 5])
def test_dual_pfaffian_and_reflection_all_N(N: int) -> None:
    rng = np.random.default_rng(9000 + N)
    ker = MasslessIKKTKernel(N)
    x = rng.normal(0.0, 0.45, size=(10, ker.d))
    M = ker.build_fermion_matrix(x)

    log_hh, u_hh = pfaffian_householder_log_unit(M)
    log_pr, u_pr = pfaffian_parlett_reid_log_unit(M)
    rel_sl, sq_sl = slogdet_consistency(M, log_pr, u_pr)

    assert abs(log_hh - log_pr) / max(1.0, abs(log_pr)) < 1e-12
    assert abs(u_hh - u_pr) < 1e-12
    assert rel_sl < 1e-12
    assert sq_sl < 1e-12

    # Reflection conjugation X_10 -> -X_10
    w = (u_pr / ker.u_ref)
    w /= abs(w)
    x_refl = x.copy()
    x_refl[9] = -x_refl[9]
    _, w_refl = ker.fermion_logabs_and_unit_phase(x_refl)
    assert abs(w_refl - np.conj(w)) < 1e-12

    if N == 2:
        assert abs(w - 1.0) < 1e-12
    if N == 3:
        assert abs(w.imag) < 1e-12


def test_negative_fermion_mutation_detected() -> None:
    rng = np.random.default_rng(12345)
    ker_good = MasslessIKKTKernel(4, drop_gamma10=False)
    ker_bad = MasslessIKKTKernel(4, drop_gamma10=True)
    x = rng.normal(0.0, 0.45, size=(10, ker_good.d))
    log_g, _ = ker_good.fermion_logabs_and_unit_phase(x)
    log_b, _ = ker_bad.fermion_logabs_and_unit_phase(x)
    assert abs(log_g - log_b) > 1.0


def test_d4_nickel_controls_and_d5_binning() -> None:
    c65 = verify_nickel_control_65()
    assert c65["passed"] is True
    assert abs(complex(*c65["pooled_C_exact"]) - 0.25) < 1e-14
    assert abs(complex(*c65["pooled_C_wrong_conjugation"]) - 0.25j) < 1e-14

    cpair = verify_nickel_commuting_pair_control()
    assert cpair["passed"] is True
    assert abs(complex(*cpair["C_at_pstar"]) - 3456.0 / 390625.0) < 1e-13

    # D5 phase-bin accumulator sum conservation and @pumice #198 validation probes
    acc = D5PhaseBinAccumulator(n_bins=16)
    phases = [np.exp(1j * th) for th in np.linspace(-math.pi + 0.05, math.pi - 0.05, 50)]
    for w in phases:
        assert acc.add_phase(complex(w), log_abs=1.0) is True
    # Probe 1: NaN rejected as omitted
    assert acc.add_phase(complex(float("nan"), 0.0), log_abs=1.0) is False
    # Probe 2: singular Pfaffian 0j rejected as omitted (not bin 8)
    assert acc.add_phase(0j, log_abs=float("-inf")) is False
    assert acc.add_phase(0j, log_abs=0.0) is False
    # Probe 3: non-unit modulus 2+0j rejected as omitted
    assert acc.add_phase(2.0 + 0.0j, log_abs=1.0) is False
    # Probe 4: non-finite log_abs rejected even with unit phase
    assert acc.add_phase(1.0 + 0.0j, log_abs=float("-inf")) is False
    rec = acc.to_record(N=5, start="test", chain="c0", block_id=0)
    assert sum(rec["counts"]) == 50
    assert rec["omitted_mass_count"] == 5
    assert abs(sum(rec["re_phase_sums"]) - sum(w.real for w in phases)) < 1e-12
    assert abs(sum(rec["im_phase_sums"]) - sum(w.imag for w in phases)) < 1e-12
    assert rec["phase_convention"] == "anchored_irrep_su2_gamma10_iI16_branch_cut_minus_pi"
    assert rec["omitted_mass_scope"] == "finite_sample_count_only_not_population_bound"

    # Probe 5: circular branch cut +pi canonicalized to -pi -> BOTH map to bin 0
    acc_cut = D5PhaseBinAccumulator(n_bins=16)
    assert acc_cut.add_phase(complex(-1.0, +0.0), log_abs=0.0) is True
    assert acc_cut.add_phase(complex(-1.0, -0.0), log_abs=0.0) is True
    rec_cut = acc_cut.to_record(N=5, start="test", chain="cut", block_id=0)
    assert rec_cut["counts"][0] == 2
    assert sum(rec_cut["counts"][1:]) == 0
    assert rec_cut["omitted_mass_count"] == 0


def test_task1_verify_json_exists_and_passes() -> None:
    p = HERE / "task1_kernel_verify.json"
    assert p.is_file(), "Run verify_kernel.py before running full pytest suite"
    data = json.loads(p.read_text(encoding="utf-8"))
    json.dumps(data, allow_nan=False)
    assert data["grades"]["kernel_cross_check"] == "PASS"
    assert data["grades"]["negative_fermion"] == "PASS"
    assert data["grades"]["d4_exporter_control"] == "PASS"
    for n_str in ("2", "3", "4", "5"):
        assert data["per_N"][n_str]["passed"] is True
