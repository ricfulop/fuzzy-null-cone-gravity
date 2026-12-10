"""Comprehensive pytest suite for Wave 55 Track 1A independent audit."""

import json
import math
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from harvest import verify_archived
from independent_sl2cq import IndependentPairExchange, IndependentShell, evaluate_cell, svd_gram_defect
from make_figures import audit_figures
from probe3_jacobi_and_pins import exact_rational_moments, finite_jacobi_resolvent
from probe4_inv1_deformation import build_inv1_independent, sm48_matrix_anomaly_traces
from verdict import classify


def test_independent_classical_edge_and_unit_band():
    sh = IndependentShell("g", 6, None, "sharp")
    alg, spec = sh.commutator_and_band_metrics()
    assert alg["edge_identity_residual"] < 1e-12
    assert alg["cross"]["interior_inputs"] < 1e-12
    assert alg["cross"]["edge_outputs"] > 10.0
    assert spec["spectral_top_shell_overlap"] == pytest.approx(1.0, abs=1e-12)
    assert spec["cross_spectral_band"] > 10.0


@pytest.mark.parametrize("profile", ["sharp", "friedrichs", "tukey", "fejer"])
def test_independent_triangular_matrix_free_matches_dense(profile):
    g = IndependentShell("g", 4, 1024, profile)
    f = IndependentShell("f", 4, 1024, profile)
    pair = IndependentPairExchange(g, f)
    total = 5
    r_dense, layout = pair.dense_block(total)
    rng = np.random.default_rng(123)
    vec = rng.normal(size=len(r_dense)) + 1j * rng.normal(size=len(r_dense))
    blocks = {tm: vec[sl].reshape(nl, nr) for tm, (nl, nr, sl) in layout.items()}

    out = pair.ra.apply_block(total, pair.rb.apply_block(total, blocks, inverse=True))
    adj_out = pair.rb.apply_block(
        total,
        pair.ra.apply_block(total, blocks, adjoint=True),
        inverse=True,
        adjoint=True,
    )
    flat_out = np.concatenate([out[tm].ravel() for tm in layout])
    flat_adj = np.concatenate([adj_out[tm].ravel() for tm in layout])
    np.testing.assert_allclose(flat_out, r_dense @ vec, atol=1e-13)
    np.testing.assert_allclose(flat_adj, r_dense.conj().T @ vec, atol=1e-13)


def test_wave46_regression_and_n32_joint_path():
    c5 = evaluate_cell(128, 5, "sharp", include_full_n8=True)
    assert c5["exchange"]["gf"]["full_gram"] == pytest.approx(189.89, rel=2e-4)

    # Confirm N=32 sharp secant between A=2^18 and A=2^23 matches -2.00
    p2 = json.loads((ROOT / "results/probe2_analysis.json").read_text())
    sh32 = p2["stress_test_n32"]["profiles"]["sharp"]["slopes"]
    assert sh32["gf_edge_secant_2p18_to_2p23"] == pytest.approx(-2.0, abs=1e-3)
    assert sh32["ggf_edge_secant_2p18_to_2p23"] == pytest.approx(-2.0, abs=1e-3)


def test_spark_archive_and_receipt_cryptographic_custody():
    data, receipt = verify_archived(
        ROOT / "results/probe2_spark_sweep.json",
        ROOT / "results/probe2_spark_sweep.receipt.json",
        ROOT / "results/probe2_spark_sweep.json.gz",
    )
    assert len(data["rows"]) == 120
    assert data["execution"]["host"] == "spark-0808"
    assert data["execution"]["paid_usd"] == 0
    assert receipt["chunks"] == 66


def test_exact_rational_moments_and_gigalean_pins():
    mg = exact_rational_moments("g", 4)
    mf = exact_rational_moments("f", 4)
    assert str(mg[0]) == "1" and str(mg[1]) == "2/3"
    assert str(mf[0]) == "1" and str(mf[1]) == "1/3"
    p3 = json.loads((ROOT / "results/probe3_jacobi_and_pins.json").read_text())
    assert p3["jacobi_seed_measure"]["max_abs_diff_vs_target_n4_to_n24"] < 1e-13
    assert p3["gigalean_pins"]["pins_checked"] == 3
    assert p3["gigalean_pins"]["all_verified"] is True
    assert p3["gigalean_pins"]["vbm_writes_performed"] == 0


def test_inv1_independent_slab_sm48_and_partial_trace_obstruction():
    f_mat, e_mat, b_mat, h_mat, t_mat, gauss_v = build_inv1_independent()
    assert len(h_mat) == 480 and gauss_v == 0
    assert np.array_equal(h_mat, h_mat.T) and np.array_equal(t_mat, t_mat.T)
    eigs = np.linalg.eigvalsh(h_mat / 100.0)
    assert (eigs[1] - eigs[0]) == pytest.approx(1.166277859729, abs=1e-10)
    sm = sm48_matrix_anomaly_traces(t_mat, remove_ec=False)
    nc = sm48_matrix_anomaly_traces(t_mat, remove_ec=True)
    assert sm["gravity_y"] == 0.0 and sm["y_cubed"] == 0.0 and sm["witten_parity"] == 0
    assert sm["operator_lift_max_residual"] < 1e-11
    assert nc["gravity_y"] == -6.0 and nc["y_cubed"] == -216.0

    p4 = json.loads((ROOT / "results/probe4_inv1_deformation.json").read_text())
    for row in p4["coordinated_deformation_obstruction"].values():
        assert row["tier1_full_shell_unit_T"]["min_op_norm_over_all_dLx_dKy"] == pytest.approx(1.0, abs=1e-10)
        assert row["tier2a_interior_boost_only_unit_T"]["min_op_norm_over_all_dKy"] == pytest.approx(1.0, abs=1e-10)
        herm = row["tier3_hermitian_interior_and_edge_amplification"]
        if herm is not None:
            assert herm["max_interior_op_norm_all_15_relations"] < 1e-12
            assert herm["complement_edge_Rxy_op_norm"] >= herm["exact_edge_amplification_lower_bound"] - 1e-12


def test_probe1_tampers_counterfactuals_lean_figures_and_verdict():
    p1 = json.loads((ROOT / "results/probe1_replay_tampers.json").read_text())
    assert p1["fresh_clone_replay"]["passed"] is True
    assert p1["fresh_clone_replay"]["pytest_passed"] == 23
    assert p1["tamper_suite"]["total"] == 20
    assert (p1["tamper_suite"]["rejected"], p1["tamper_suite"]["accepted"]) == (13, 7)

    cf = json.loads((ROOT / "results/probe5_counterfactuals.json").read_text())
    assert cf["all_match_target_verdict"] is True
    assert set(cf["verdict_map"]) == {"F0", "F1", "F2", "F3", "F123"}

    lean = json.loads((ROOT / "results/probe5_lean.json").read_text())
    assert lean["target_lean_replay"]["theorems"] == 27
    assert lean["target_lean_replay"]["mutations_killed"] == 27
    assert lean["audit_lean_certificate"]["theorems"] == 24
    assert lean["audit_lean_certificate"]["mutations_killed"] == 24
    assert lean["audit_lean_certificate"]["axioms_used"] == []

    figs = audit_figures(ROOT / "figures")
    assert len(figs) == 3

    ev = json.loads((ROOT / "results/evidence.json").read_text())
    assert classify(ev) == "AMENDED"


def test_folder_hygiene():
    banned = bytes((111, 114, 120))
    private = tuple(b"/" + seg + b"/" for seg in (b"Users", b"home", b"private/tmp", b"Volumes", b"mnt"))
    for p in ROOT.rglob("*"):
        assert p.name not in ("__pycache__", ".pytest_cache") and p.suffix != ".pyc", str(p)
        if p.is_file():
            raw = p.read_bytes()
            assert banned not in raw.lower(), p.relative_to(ROOT).as_posix()
            assert not any(tok in raw for tok in private), p.relative_to(ROOT).as_posix()
