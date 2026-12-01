"""Pytest verification suite for Bridge D (D = 4, 6, 10 SUSY, chiral branes, and HMC)."""

from __future__ import annotations

import numpy as np
import pytest
import torch

from critical_ikkt_susy_branes import (
    compute_moving_probe_veff,
    compute_static_noncommuting_vs_bps_across_D,
    construct_6d_chiral_branes_and_sm_embedding,
    verify_clifford_and_supertraces,
)
from modal_critical_ikkt_sweep import (
    build_suN_basis_and_f,
    build_weyl_spinor_matrices,
    eval_0d_action_and_parts,
    exact_free_su2_dmat_energy,
    pfaffian_slog_np,
    run_critical_0d_hmc_core,
    run_critical_1d_qm_hmc_core,
)


@pytest.fixture
def torch_float64_guard():
    prev = torch.get_default_dtype()
    torch.set_default_dtype(torch.float64)
    try:
        yield
    finally:
        torch.set_default_dtype(prev)


def test_part1_clifford_and_supertrace_uniqueness():
    res = verify_clifford_and_supertraces()
    for D_s, s_exp in (("4", 4), ("6", 8), ("10", 16)):
        c = res[D_s]
        assert c["s_real_supercharges"] == s_exp
        assert c["clifford_max_err"] < 1e-13
        assert c["spatial_clifford_max_err"] < 1e-13
        assert c["spatial_herm_max_err"] < 1e-13
        assert c["general_flux_err"] < 1e-12
        st = c["moving_probe_supertraces"]
        assert abs(st["STr_M0"]) < 1e-13
        assert abs(st["STr_M2"]) < 1e-12
        if D_s == "10":
            assert abs(st["STr_M4"]) < 1e-11
            assert abs(st["STr_M6"]) < 1e-10
            assert st["STr_M8"] > 0.3
            assert c["weyl_sym_max_err"] < 1e-13
            assert abs(c["general_flux_STr_Sigma2"]) < 1e-12
        else:
            assert st["STr_M4"] > 0.4
            assert st["STr_M6"] > 10.0
            assert c["general_flux_STr_Sigma2"] > 0.1


def test_part1_su3_fd_operators_and_moving_probe():
    static_res = compute_static_noncommuting_vs_bps_across_D()
    for D_s in ("4", "6", "10"):
        sc = static_res[D_s]
        for key in ("fd_check_noncommuting", "fd_check_bps"):
            chk = sc[key]
            assert chk["max_err_K_B_raw_vs_fd"] < 1e-7
            assert chk["max_err_K_B_cov_vs_fd"] < 1e-7
            assert chk["max_err_D_F_vs_3x3_trace"] < 1e-13
            assert chk["max_err_u_chi_isospectral"] < 1e-13
        assert sc["bps_max_abs_E_SUSY"] < 1e-12
        r24 = sc["noncommuting_rows"][-1]["r3_E_SUSY"]
        if D_s == "10":
            assert abs(r24) < 1e-3
        else:
            assert r24 < -2.0

    mp = compute_moving_probe_veff()
    lat = mp["lattice_determinant_cross_check"]
    for D_s in ("4", "6", "10"):
        assert lat[D_s]["rel_err"] < 1e-12

    byD = mp["by_dimension"]
    assert byD["10"]["a1_schwinger_v2"] == pytest.approx(0.0, abs=1e-15)
    assert byD["10"]["delta_metric_g_rr_coeff_pair"] == pytest.approx(0.0, abs=1e-15)
    assert byD["10"]["V_eff_v4_r7_coeff_pair"] == pytest.approx(-15.0 / 16.0, rel=1e-14)
    assert byD["6"]["delta_metric_g_rr_coeff_pair"] == pytest.approx(-1.0, rel=1e-14)
    assert byD["6"]["V_eff_v4_r7_coeff_pair"] == pytest.approx(-25.0 / 32.0, rel=1e-14)
    assert byD["4"]["delta_metric_g_rr_coeff_pair"] == pytest.approx(-1.5, rel=1e-14)
    assert byD["4"]["V_eff_v4_r7_coeff_pair"] == pytest.approx(-45.0 / 64.0, rel=1e-14)


def test_part1_6d_chiral_branes_and_sm_anomalies():
    ch = construct_6d_chiral_branes_and_sm_embedding()
    raw = ch["raw_6d_commutator_rank_nullity"]
    assert raw["sm_unbroken_comm_err"] < 1e-13
    assert raw["D_raw_herm_err"] < 1e-13
    assert raw["raw_index_nL_minus_nR"] == 0

    for name, exp_ind, exp_L, exp_R in [
        ("AB_QL_LL", 3, 3, 0),
        ("AC_uR_dR_eR_nuR", -3, 0, 3),
        ("BC_Higgs_no_chiral", 0, 0, 0),
    ]:
        s2 = ch["fuzzy_s2_cubed_dense_sectors"][name]
        assert s2["anticomm_D6_Gamma6_err"] < 1e-13
        assert s2["n_L"] == exp_L
        assert s2["n_R"] == exp_R
        assert s2["index_nL_minus_nR"] == exp_ind
        assert abs(s2["trace_Gamma6"] - exp_ind) < 1e-12

        tor = ch["magnetized_torus_cubed_sectors"][name]
        assert tor["dense_4D_T1xT2_anticomm_err"] < 1e-12
        assert tor["dense_4D_T1xT2_nL_minus_nR"] == exp_ind
        assert tor["exact_6D_index"] == exp_ind
        for fac in tor["factors"]:
            assert fac["plaquette_err"] < 1e-13
            assert fac["gw_anticomm_err"] < 1e-12

    na = ch["fuzzy_s2_cubed_all_nonabelian_222_vs_533"]
    assert na["exact_6D_zero_modes"] == 3
    assert na["exact_6D_chiral_index"] == 3

    anom = ch["standard_model_anomaly_check"]
    assert anom["n_generations"] == 3
    assert anom["total_weyl_fermions_incl_nuR"] == 48
    assert abs(anom["tr_Y_gravitational_anomaly"]) < 1e-13
    assert abs(anom["tr_SU3_sq_Y_anomaly"]) < 1e-13
    assert abs(anom["tr_SU2_sq_Y_anomaly"]) < 1e-13
    assert abs(anom["tr_Y_cubed_anomaly"]) < 1e-13
    assert anom["n_su2_doublets_witten_even"] == 12


def test_part2_pfaffian_autograd_and_weyl_haar(torch_float64_guard):
    rng = np.random.default_rng(20261211)

    for n in (10, 48, 128):
        R = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        S = R - R.T
        ph1, lap1 = pfaffian_slog_np(S)
        sgn_d, lad_d = torch.linalg.slogdet(torch.tensor(S, dtype=torch.complex128))
        assert abs(ph1 * ph1 - complex(sgn_d.item())) < 1e-11
        assert abs(2.0 * lap1 - float(lad_d.item())) / max(abs(float(lad_d.item())), 1.0) < 1e-12
        S_swap = S.copy()
        S_swap[[0, 1], :] = S_swap[[1, 0], :]
        S_swap[:, [0, 1]] = S_swap[:, [1, 0]]
        ph2, lap2 = pfaffian_slog_np(S_swap)
        assert abs(ph1 + ph2) < 1e-11
        assert abs(lap1 - lap2) < 1e-12

    for D_dim in (4, 6, 10):
        sigs_t = torch.tensor(build_weyl_spinor_matrices(D_dim), dtype=torch.complex128)
        for N in (2, 3, 4):
            d_sun = N * N - 1
            T_np, f_np = build_suN_basis_and_f(N, need_f=True)
            assert np.max(np.abs(np.einsum("aij,bji->ab", T_np, T_np) - np.eye(d_sun))) < 1e-13
            T_t = torch.tensor(T_np, dtype=torch.complex128)
            f_t = torch.tensor(f_np, dtype=torch.float64)
            x_np = rng.normal(size=(2, D_dim, d_sun))
            x_t = torch.tensor(x_np, dtype=torch.float64, requires_grad=True)

            def eval_act(x_in):
                return eval_0d_action_and_parts(
                    x_in, T_t, N, D_dim, g_ym=1.0, c_temp_comm=0.8,
                    mu0=1.0, mu3=1.0, mu_int=1.0, susy=True, f_t=f_t, sigs_t=sigs_t,
                )

            S_val, parts_val = eval_act(x_t)
            g_auto = torch.autograd.grad(S_val.sum(), x_t)[0].detach().numpy()
            eps = 1e-4
            for mu in (0, D_dim - 1):
                xp = x_np.copy(); xp[0, mu, 0] += eps
                xm = x_np.copy(); xm[0, mu, 0] -= eps
                sp, _ = eval_act(torch.tensor(xp))
                sm, _ = eval_act(torch.tensor(xm))
                g_fd = float((sp[0] - sm[0]).item()) / (2.0 * eps)
                assert abs(g_fd - g_auto[0, mu, 0]) / max(abs(g_auto[0, mu, 0]), 1.0) < 1e-8

            M_val = parts_val["M_ferm"]
            if D_dim == 10 and N == 2:
                ph_n2, _ = pfaffian_slog_np(M_val[0].detach().numpy())
                assert abs(ph_n2 - 1.0) < 1e-12
            if D_dim == 10 and N == 4:
                ph_n4, _ = pfaffian_slog_np(M_val[0].detach().numpy())
                assert abs(ph_n4.imag) > 1e-3

    # Exact Weyl-Haar free SU(2) D=4 internal energy benchmark at T=1, mu=1
    e4 = exact_free_su2_dmat_energy(4, T=1.0, mu0=1.0, mus=1.0)
    assert abs(e4 - 9.522892729979) < 1e-10
    e6 = exact_free_su2_dmat_energy(6, T=1.0, mu0=1.0, mus=1.0)
    e10 = exact_free_su2_dmat_energy(10, T=1.0, mu0=1.0, mus=1.0)
    assert e4 < e6 < e10


def test_part2_hmc_engines_smoke(torch_float64_guard):
    res0 = run_critical_0d_hmc_core(
        dict(tag="pytest_0d_g0_D4_N2", D=4, N=2, g_ym=0.0, mu0=1.0, mu3=1.0, mu_int=1.0,
             n_chains=4, n_warmup=60, n_meas=80, n_steps=8, init_eps=0.14, seed=9101),
        device_str="cpu",
    )
    assert np.isfinite(res0["sd_ward"]["ratio"])
    assert 0.90 < res0["sd_ward"]["ratio"] < 1.10

    res1 = run_critical_1d_qm_hmc_core(
        dict(tag="pytest_1d_g0_D4_N2", D=4, N=2, Nt=16, T=1.0, mu0=1.0, mus=1.0, g_ym=0.0,
             n_chains=4, n_warmup=60, n_meas=80, n_steps=8, init_eps=0.18, seed=9102),
        device_str="cpu",
    )
    assert np.isfinite(res1["observables"]["H_virial"]["mean"])
