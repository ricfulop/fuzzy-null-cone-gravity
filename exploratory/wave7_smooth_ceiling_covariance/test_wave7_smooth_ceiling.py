#!/usr/bin/env python3
"""Pytest verification suite for Wave 7B: Smooth-Ceiling Finite-Trace Covariance."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

import wave7_smooth_ceiling_lab as w7

LEAN_BIN = "/Users/ricfulop/.elan/bin/lean"
REPO_LEAN = Path(__file__).resolve().parent / "wave7_smooth_ceiling.lean"
ART_LEAN = Path(w7.DEFAULT_OUT_DIR) / "wave7_smooth_ceiling.lean"


@pytest.fixture(scope="module")
def wave7_payload(tmp_path_factory: pytest.TempPathFactory) -> dict:
    # Run live into DEFAULT_OUT_DIR unless caller overrides WAVE7_OUT_DIR
    return w7.run_all()


def test_lean4_proofs_compile_cleanly_no_sorry_no_warnings() -> None:
    for path in (REPO_LEAN, ART_LEAN):
        assert path.is_file(), f"Missing Lean file {path}"
        proc = subprocess.run([LEAN_BIN, str(path)], capture_output=True, text=True, check=False)
        assert proc.returncode == 0, f"Lean failed on {path}:\n{proc.stdout}\n{proc.stderr}"
        combined = proc.stdout + proc.stderr
        assert "sorry" not in combined.lower()
        assert "warning:" not in combined.lower()
        assert "depends on axioms:" in combined
        assert "sorryAx" not in combined


def test_wave7_positive_and_negative_controls(wave7_payload: dict) -> None:
    pos = wave7_payload["positive_controls"]
    assert pos["sharp_vs_odc_err"] < 1e-13
    assert pos["smooth_vs_dense_err"] < 1e-13
    assert pos["lean_factorization_matrix_err"] < 1e-13
    assert pos["commuting_const_filter_err"] < 1e-14

    gsl = wave7_payload["gsl_pareto_frontier"]
    assert gsl["sharp_vs_u3_parity_err"] < 1e-12

    neg = wave7_payload["smooth_ramp_experiments"]["negative_controls"]
    assert neg["overshoot_inflation_ratio"] > 1.5
    assert neg["undressed_ir_2_3_defect_l2"] > 7.0


def test_discrete_cauchy_schwarz_and_linear_frobenius_optimality(wave7_payload: dict) -> None:
    s = wave7_payload["smooth_ramp_experiments"]
    assert wave7_payload["meta"]["jmax8_interior_algebra_err"] < 1e-12
    assert wave7_payload["meta"]["jmax10_interior_algebra_err"] < 1e-12

    by_kw = {(r["kind"], r["width"]): r for r in s["jmax8_ramp_scan"]}
    for r in s["jmax8_ramp_scan"]:
        assert r["cauchy_schwarz"]["cs_ratio"] >= 1.0 - 1e-12

    # Cauchy-Schwarz linear optimality: for Delta >= 8, linear strictly beats cosine_hann & cinf_bump in Frobenius norm
    for w in (8.0, 12.0, 16.0, 24.0):
        assert by_kw[("linear", w)]["frob_comm_l2"] < by_kw[("cosine_hann", w)]["frob_comm_l2"]
        assert by_kw[("cosine_hann", w)]["frob_comm_l2"] < by_kw[("cinf_bump", w)]["frob_comm_l2"]
    assert by_kw[("linear", 24.0)]["frob_comm_l2"] < 0.46 * by_kw[("sharp", 0.0)]["frob_comm_l2"]

    # j_max=10 scaling: narrow ramp Delta=4 < boost step (~7-9) transiently exceeds sharp wavepacket,
    # whereas wide ramp Delta=24 suppresses wavepacket defect > 20x and Frobenius commutator > 2.5x
    j10 = {(r["kind"], r["width"]): r for r in s["jmax10_scaling"]}
    assert j10[("linear", 4.0)]["jmax10_abs_defect_l2"] > j10[("sharp", 0.0)]["jmax10_abs_defect_l2"]
    assert j10[("linear", 24.0)]["jmax10_abs_defect_l2"] < 0.05 * j10[("sharp", 0.0)]["jmax10_abs_defect_l2"]
    assert j10[("linear", 24.0)]["jmax10_frob_comm_l2"] < 0.40 * j10[("sharp", 0.0)]["jmax10_frob_comm_l2"]
    assert s["jmax10_linear_frob_loglog_slope"] < -0.5
    assert s["jmax10_linear_comm_loglog_slope"] < -0.5


def test_gsl_pareto_frontier_preservation(wave7_payload: dict) -> None:
    gsl = wave7_payload["gsl_pareto_frontier"]
    assert gsl["Delta_S_gen_exact"] > 0.10
    for curve in gsl["curves"]:
        for row in curve["rows"]:
            assert row["gsl_preserved"] is True
            assert row["Delta_S_II1"] > 0.0
    pareto = {(p["kind"], p["width"]): p for p in wave7_payload["pareto_summary"]}
    # Goldilocks k=28 smooth ceiling improves GSL accuracy while keeping high surviving trace (> 0.985)
    assert pareto[("cinf_bump", 16.0)]["gsl_err_k28"] < pareto[("sharp", 0.0)]["gsl_err_k28"]
    assert pareto[("cinf_bump", 16.0)]["surv_trace_k28"] > 0.99
    assert pareto[("linear", 16.0)]["frob_comm_l2"] < pareto[("sharp", 0.0)]["frob_comm_l2"]
