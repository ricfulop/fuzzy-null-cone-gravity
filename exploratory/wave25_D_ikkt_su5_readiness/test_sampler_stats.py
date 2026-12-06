"""Smoke, parity, and statistical control tests for sampler, stats, and PyTorch FP64 kernel."""
from __future__ import annotations

import numpy as np
import pytest

from exporters import pool_d4_blocks
from kernel import MasslessIKKTKernel
from sampler import run_hmc_chain
from spark_bench import _torch_batched_pq_action_and_grad, get_host_telemetry, get_peak_rss_mb
from stats import geyer_iat


def test_geyer_iat_iid_vs_ar1() -> None:
    rng = np.random.default_rng(7701)
    iid = rng.standard_normal(4000)
    tau_iid = geyer_iat(iid)
    assert 0.49 <= tau_iid <= 1.2

    # AR(1) with phi=0.8 has theoretical half-convention tau = 0.5 + 0.8/(1-0.8) = 4.5
    ar = np.zeros(6000)
    for i in range(1, len(ar)):
        ar[i] = 0.8 * ar[i - 1] + rng.standard_normal()
    tau_ar = geyer_iat(ar)
    assert 3.0 <= tau_ar <= 6.5

    # Constant series returns 0.5
    assert geyer_iat(np.ones(200)) == 0.5


def test_hmc_smoke_n2_and_exporters() -> None:
    res = run_hmc_chain(
        N=2,
        chain_name="smoke_su2",
        start_kind="spread",
        seed=9901,
        burn=20,
        target_rows=60,
        h_init=0.08,
        min_steps=5,
        max_steps=8,
        export_block_size=30,
    )
    assert res["prod_rows"] == 60
    assert res["stats"]["acceptance"] >= 0.5
    # N=2 must have exact unit phase +1
    assert abs(res["stats"]["phase_nominal_B"]["mean_re"] - 1.0) < 1e-11
    assert abs(res["stats"]["phase_nominal_B"]["mean_im"]) < 1e-11
    assert res["stats"]["phase_nominal_B"]["snr"] is None
    assert res["stats"]["phase_nominal_B"]["snr_status"] == "exact_constant_unit_phase"
    # Short 60-row chain must fail block qualification
    assert res["stats"]["qualified_blocks"] is False
    # D4 and D5 exports must cover all 60 rows in 2 blocks of 30
    assert len(res["d4_blocks"]) == 2
    assert len(res["d5_blocks"]) == 2
    pooled = pool_d4_blocks(res["d4_blocks"])
    assert pooled["total_count"] == 60
    assert abs(complex(*pooled["D"]) - 60.0) < 1e-11
    assert sum(sum(b["counts"]) for b in res["d5_blocks"]) == 60


def test_torch_fp64_batched_parity_against_scipy_cpu() -> None:
    torch = pytest.importorskip("torch")
    rng = np.random.default_rng(7702)
    for N in (2, 3, 4):
        ker = MasslessIKKTKernel(N)
        B = 2
        x_np = rng.normal(0.0, 0.45, size=(B, 10, ker.d))

        T_c = torch.tensor(ker.T, dtype=torch.complex128)
        L_c_ab = torch.tensor(ker._L_c_ab, dtype=torch.float64)
        L_ab_c = torch.tensor(ker._L_ab_c, dtype=torch.complex128)
        neg_i_gbar = torch.tensor(-1j * ker.gbar, dtype=torch.complex128)
        gbar_flat = torch.tensor(ker._gbar_flat, dtype=torch.complex128)
        eye_M = torch.eye(ker.dim_M, dtype=torch.complex128).unsqueeze(0)

        with torch.no_grad():
            S_pq_t, S_B_t, log_pf_t, grad_t = _torch_batched_pq_action_and_grad(
                torch,
                torch.tensor(x_np, dtype=torch.float64),
                T_c,
                L_c_ab,
                L_ab_c,
                neg_i_gbar,
                gbar_flat,
                eye_M,
                ker.d,
                ker.dim_M,
            )

        for b in range(B):
            S_pq_c, grad_c = ker.pq_action_and_grad(x_np[b])
            S_B_c = ker.bosonic_action_only(x_np[b])
            log_pf_c = S_B_c - S_pq_c
            assert abs(float(S_B_t[b].item()) - S_B_c) / max(1.0, abs(S_B_c)) < 1e-12
            assert abs(float(log_pf_t[b].item()) - log_pf_c) / max(1.0, abs(log_pf_c)) < 1e-12
            rel_g = float(np.linalg.norm(grad_t[b].numpy() - grad_c) / max(1.0, float(np.linalg.norm(grad_c))))
            assert rel_g < 1e-12


def test_host_telemetry_fields() -> None:
    t = get_host_telemetry()
    assert t["peak_rss_mb"] > 0.0
    assert get_peak_rss_mb() > 0.0
    assert len(t["loadavg_1_5_15"]) == 3
