"""Unit, physics-control, guard, Lean, and hygiene verification suite for Wave 25 Lane D3."""
from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

import numpy as np
import pytest

from flow import integrate_flow
from kernel_fast import HolomorphicIKKT
from kernel_reference import DenseMatrixReference
from run_d3 import get_peak_rss_mb, read_mem_available_mb, wait_for_memory_guard
from sampler import run_t0_reference_hmc

ROOT = Path(__file__).resolve().parent
FREEZE_V2_SHA = "9de877f86ef822b30c00a2bbfd3097156126fc90"
BANNED_TOKEN = (chr(111) + chr(114) + chr(120)).encode()


def test_su2_exact_analytic_pfaffian_modulus_and_unit_phase():
    """Krauth-Staudacher / Austing-Wheater exact SU(2) identity: Pf M(x)/Pf M(ref) = (det(x^T x)/det(ref^T ref))^4 > 0."""
    model = HolomorphicIKKT(2)
    rng = np.random.default_rng(25377)
    ref_gram = float(np.linalg.det(model.anchor_x.T @ model.anchor_x))
    for _ in range(4):
        x = rng.normal(0.0, 0.7, size=(10, 3))
        ev = model.evaluate_holomorphic(x, need_hess=False, need_phase=True)
        expected_delta = 4.0 * math.log(float(np.linalg.det(x.T @ x)) / ref_gram)
        assert abs((ev["logabs_pf"] - model.anchor_logabs) - expected_delta) < 1e-10
        assert abs(ev["pf_unit_rel"] - 1.0) < 1e-11


def test_su3_real_subspace_invariance_obstruction():
    """Verify Pf M(x) in R and Im G(x) = 0 on R^80 at SU(3), trapping holomorphic flow in R^80."""
    model = HolomorphicIKKT(3)
    rng = np.random.default_rng(25388)
    anchor_u = model.anchor_x / float(np.linalg.norm(model.anchor_x))
    for _ in range(4):
        x = 4.0 * anchor_u + rng.normal(0.0, 0.3, size=(10, 8))
        ev = model.evaluate_holomorphic(x, need_hess=False, need_phase=True)
        assert abs(ev["pf_unit_rel"].imag) < 1e-12
        assert float(np.max(np.abs(ev["grad"].imag))) < 1e-12
        fs = integrate_flow(model, x, 0.004, g0=20.0, rk_steps=2, need_jacobian=False, need_phase=True)
        assert fs["max_imag_z"] < 1e-12


def test_dual_kernel_agreement_and_mutation_fails():
    """Dual independent kernels agree on complex SU(3); mutating gammaBar^10 breaks agreement."""
    m = HolomorphicIKKT(3)
    r = DenseMatrixReference(3)
    rng = np.random.default_rng(25399)
    z = rng.normal(0.0, 0.5, size=(10, 8)) + 1j * rng.normal(0.0, 0.15, size=(10, 8))
    ef = m.evaluate_holomorphic(z, need_hess=True, need_phase=True)
    er = r.evaluate_analytic(z, need_phase=True)
    assert abs(ef["sb"] - er["sb"]) < 1e-12
    assert abs(ef["pf_unit_rel"] - er["pf_unit_rel"]) < 1e-12
    assert float(np.linalg.norm(ef["grad"] - er["grad"]) / np.linalg.norm(er["grad"])) < 1e-12

    # Mutation: dropping gammaBar^10 must break complex-config agreement.
    m_mut = HolomorphicIKKT(3, drop_gamma10=True)
    ef_mut = m_mut.evaluate_holomorphic(z, need_hess=False, need_phase=True)
    assert float(np.linalg.norm(ef_mut["grad"] - er["grad"]) / np.linalg.norm(er["grad"])) > 1e-2


def test_nickel_d4_two_block_exporter_exact_control():
    """Verify nickel #65 synthetic two-block D4 pooling control: exact C=1/4 vs buggy i/4."""
    h_mat = np.diag([0.5, -0.5, 0.0]).astype(np.complex128)
    # Block 0: (w, Q+, Q-) = (1, 0, 0); Block 1: (i, iH, -iH)
    samples = [
        (1.0 + 0.0j, np.zeros((3, 3), dtype=np.complex128), np.zeros((3, 3), dtype=np.complex128)),
        (1.0j, 1.0j * h_mat, -1.0j * h_mat),
    ]
    d_sum = sum(w for w, _, _ in samples)
    u_plus = sum(w * qp for w, qp, _ in samples)
    u_minus = sum(w * qm for w, _, qm in samples)
    m_sum = sum(w * complex(np.trace(qm @ qp)) for w, qp, qm in samples)

    assert abs(d_sum - (1.0 + 1.0j)) < 1e-15
    assert np.allclose(u_plus, -h_mat, atol=1e-15)
    assert np.allclose(u_minus, h_mat, atol=1e-15)
    assert abs(m_sum - 0.5j) < 1e-15

    c_exact = m_sum / d_sum - complex(np.trace(u_minus @ u_plus)) / (d_sum * d_sum)
    assert abs(c_exact - 0.25) < 1e-15

    # Mutation: conjugating the mean <Q(+p)>_w^dagger <Q(+p)>_w divides by |D|^2 and gives wrong i/4.
    c_buggy = m_sum / d_sum - complex(np.trace(u_plus.conj().T @ u_plus)) / (d_sum.conjugate() * d_sum)
    assert abs(c_buggy - 0.25j) < 1e-15
    assert abs(c_buggy - c_exact) > 0.3


def test_d5_block_exporter_accounting_on_su2_micro_chain():
    """Verify pumice #277 / krypton #283 per-block sign+invalid+max|Im w| export contract."""
    m2 = HolomorphicIKKT(2)
    out = run_t0_reference_hmc(
        m2, seed=25311, init_kind="spread", warmup=4, sweeps=8,
        h_init=0.08, steps_range=(4, 6), radial_every=8,
        d4_p_grid=[0.0, 1.0], n_blocks=2,
    )
    d5 = out["d5_export"]
    assert d5["is_two_sign_real_sector"] is True
    assert len(d5["blocks"]) == 2
    for blk in d5["blocks"]:
        assert blk["count"] == 4
        assert blk["n_pos"] == 4 and blk["n_neg"] == 0 and blk["n_invalid"] == 0
        assert blk["max_abs_im_w"] < 1e-11
        assert sum(blk["phase_bin_counts_16"]) == 4


def test_memory_guard_and_peak_rss(tmp_path: Path):
    """Verify Erratum 68 MemAvailable guard backs off / fails closed when RAM < 2x estimated peak RSS."""
    mem_ok = tmp_path / "meminfo_ok"
    mem_ok.write_text("MemTotal:       123904000 kB\nMemAvailable:   14336000 kB\n")
    assert abs(read_mem_available_mb(mem_ok) - 14000.0) < 1e-6
    assert wait_for_memory_guard(512.0, max_wait_sec=0, proc_meminfo=mem_ok, sleep_sec=0) == 14000.0

    mem_low = tmp_path / "meminfo_low"
    mem_low.write_text("MemTotal:       123904000 kB\nMemAvailable:    512000 kB\n")
    with pytest.raises(RuntimeError, match="MemAvailable"):
        wait_for_memory_guard(512.0, max_wait_sec=0, proc_meminfo=mem_low, sleep_sec=0)

    assert get_peak_rss_mb() > 1.0


def test_lean_status_pure_init_zero_sorry():
    status = json.loads((ROOT / "lean_status.json").read_text())
    assert "4.36.0" in status["version"]
    assert status["exit"] == 0
    assert status["theorems"] >= 16
    assert status["warnings"] == 0
    assert status["sorry"] == 0
    assert status["native_decide"] == 0
    assert set(status["axioms"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert len(status["live_mutations"]) >= 4
    assert all(m["exit"] != 0 and "error:" in m["first_error"] for m in status["live_mutations"].values())


def test_hygiene_strict_json_banned_token_decisions_and_freeze_immutability():
    def reject_constant(v):
        raise ValueError(f"Non-RFC8259 constant: {v}")

    for path in ROOT.rglob("*"):
        if path.is_file():
            assert BANNED_TOKEN not in path.read_bytes().lower(), f"Banned token in {path}"
            if path.suffix == ".json":
                json.loads(path.read_text(), parse_constant=reject_constant)

    rows = (ROOT / "decisions.tsv").read_text().splitlines()[1:]
    ids = [r.split("\t")[0] for r in rows]
    assert len(rows) == len(set(rows)) == len(set(ids))

    # Verify frozen v2 files remain byte-identical to commit 9de877f.
    if subprocess.run(["git", "rev-parse", "--git-dir"], cwd=ROOT, capture_output=True).returncode == 0:
        prefix = subprocess.check_output(["git", "rev-parse", "--show-prefix"], cwd=ROOT, text=True).strip()
        for fname in ("design_gate.json", "verdict.py", "test_verdict.py"):
            frozen_bytes = subprocess.check_output(["git", "show", f"{FREEZE_V2_SHA}:{prefix}{fname}"], cwd=ROOT)
            assert (ROOT / fname).read_bytes() == frozen_bytes, f"Frozen file mutated: {fname}"
        commit_msgs = subprocess.check_output(["git", "log", "--format=%B", "70cee3f..HEAD"], cwd=ROOT)
        assert BANNED_TOKEN not in commit_msgs.lower()
