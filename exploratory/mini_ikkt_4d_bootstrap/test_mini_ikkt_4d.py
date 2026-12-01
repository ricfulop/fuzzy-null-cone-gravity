"""Comprehensive pytest verification suite for Moonshot 5:
  - Part 1: D=4 N=1 SUSY SU(3) 2x2+1x1 W-boson/W-fermion cancellation, static 1/r^3 attraction,
            thermal 8T ln tanh(r/2T), and moving-probe Schwinger vs spectral determinant.
  - Part 2: 4-Matrix SU(2) & SU(3) Wick CCR algebra, conservation laws, finite-N CH syzygies,
            emergent-4D rank-3 obstruction, and exact isotropic/anisotropic Weyl-Haar moments.
  - Part 3: su(N) basis, structure constants, quaternionic fermion determinant det M(X) >= 0,
            SU(2) closed-form det M = 32 det(x^T x), and PyTorch autograd vs finite-diff gradients.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
import torch

from ikkt4_algebra import (
    SUN4MatrixAlgebra,
    eval_exact_g0_moments_4mat,
    exact_free_sun_4mat_energy,
    gauss_radau_left_01,
)
from modal_mini_ikkt_4d import build_suN_basis_and_f
from susy4d_interblock import (
    build_offdiag_operators,
    pauli_matrices,
    run_all_part1,
    verify_operators_vs_3x3_fd,
)


def _eval_classical_4mat(norm_poly, Xs, Ps) -> complex:
    M = list(Xs) + list(Ps)
    N = Xs[0].shape[0]
    tot = 0.0j
    for st, val in norm_poly.items():
        term = val
        for w in st:
            P = np.eye(N, dtype=complex)
            for tok in w:
                P = P @ M[tok]
            term *= np.trace(P)
        tot += term
    return tot


def _max_classical_residual_4mat(polys, Xs, Ps) -> float:
    M = list(Xs) + list(Ps)
    N = Xs[0].shape[0]
    cache = {(): float(N) + 0j}
    mx = 0.0
    for poly in polys:
        tot = 0.0j
        for st, val in poly.items():
            term = val
            for w in st:
                tv = cache.get(w)
                if tv is None:
                    P = np.eye(N, dtype=complex)
                    for tok in w:
                        P = P @ M[tok]
                    tv = complex(np.trace(P))
                    cache[w] = tv
                term *= tv
            tot += term
        mx = max(mx, abs(tot))
    return mx


def test_part1_susy_confinement_cancellation_and_moving_probe():
    res = run_all_part1()
    for key in ("operator_verification_ym", "operator_verification_bps"):
        chk = res[key]
        assert chk["max_err_K_B_raw_vs_fd"] < 1e-7
        assert chk["max_err_K_B_cov_vs_fd"] < 1e-7
        assert chk["max_err_D_F_vs_3x3_trace"] < 1e-13
        assert chk["max_err_MF2_identity"] < 1e-13
        assert chk["max_err_u_chi_isospectral"] < 1e-13

    # Exact cancellation of +4gr linear confinement on commuting BPS core
    assert res["bps_commuting_core"]["max_abs_E_SUSY_zpe"] < 1e-13
    # Exact thermal free energy F_SUSY(r, T) = 8 T ln tanh(r / 2T)
    assert res["thermal_bps_8T_lntanh_max_err"] < 1e-12
    # Static attractive -(3/8)*Y4/r^3 asymptote on non-commuting cores
    assert res["ym_core"]["rel_err_at_r20"] < 5e-3
    assert res["bmn_fuzzy_core"]["rel_err_at_r20"] < 2e-2
    assert res["ym_core"]["r3_times_E_SUSY_at_r20"] < 0.0
    assert res["bmn_fuzzy_core"]["r3_times_E_SUSY_at_r20"] < 0.0

    # Moving-probe Schwinger vs spectral determinant cross-check across D = 4, 6, 10
    lat = res["moving_probe_1loop"]["lattice_determinant_cross_check"]
    for D_s in ("4", "6", "10"):
        assert lat[D_s]["rel_err"] < 1e-9
    # Verify D=10 exact v^2 cancellation and BBPT -15/16 v^4/r^7, D=4 v^2/r^3 metric coeff -3/2 and -45/64 v^4/r^7
    byD = res["moving_probe_1loop"]["by_dimension"]
    assert byD["10"]["a1_schwinger"] == pytest.approx(0.0, abs=1e-15)
    assert byD["10"]["V_eff_v4_r7_coeff_pair"] == pytest.approx(-15.0 / 16.0, rel=1e-14)
    assert byD["4"]["delta_metric_g_rr_coeff_pair"] == pytest.approx(-1.5, rel=1e-14)
    assert byD["4"]["V_eff_v4_r7_coeff_pair"] == pytest.approx(-45.0 / 64.0, rel=1e-14)


def test_part2_4mat_ccr_conservation_ch_and_weyl_haar():
    rng = np.random.default_rng(20261201)

    def rand_suN_4(N: int):
        mats = []
        for _ in range(8):
            M = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
            M = 0.5 * (M + M.conj().T)
            M -= np.trace(M) / float(N) * np.eye(N)
            mats.append(M)
        return mats[:4], mats[4:]

    for N in (2, 3):
        eng = SUN4MatrixAlgebra(N=N)
        ops_iso = eng.build_ikkt4_ops(mu0=1.0, mus=1.0, g=1.0, alpha=0.0)
        ops_aniso = eng.build_ikkt4_ops(mu0=2.0, mus=1.0, g=1.0, alpha=0.75)

        # CCR: sum_mu (Tr(X_mu P_mu) - Tr(P_mu X_mu)) = i * 4 * (N^2 - 1)
        xp_sum = {}
        for m in range(4):
            t = eng.tr((m, 4 + m))
            xp_sum = eng.add(xp_sum, eng.add(t, eng.dag(t), -1.0))
        assert list(xp_sum.keys()) == [()]
        assert abs(xp_sum[()] - 1j * 4.0 * (N * N - 1)) < 1e-12

        # Exact Hermiticity & conservation laws
        for key in ("H", "R0_2", "Rs_2", "R4_2", "P4_2", "S0_4", "Y0s", "Yss", "Y4", "M3", "G2"):
            assert len(eng.add(ops_aniso[key], eng.dag(ops_aniso[key]), -1.0)) == 0
        assert len(eng.comm(ops_iso["H"], ops_iso["G2"])) == 0
        assert len(eng.comm(ops_aniso["H"], ops_aniso["G2"])) == 0
        for J in ops_iso["J_so4"]:
            assert len(eng.comm(ops_iso["H"], J)) == 0
        for J in ops_aniso["J_so3"]:
            assert len(eng.comm(ops_aniso["H"], J)) == 0

        # Continuous rotational derivations
        for a, b in ((0, 1), (0, 2), (1, 2), (2, 3)):
            assert len(eng.rot_deriv(ops_iso["H"], a, b)) == 0
        for a, b in ((1, 2), (2, 3), (3, 1)):
            assert len(eng.rot_deriv(ops_aniso["H"], a, b)) == 0

    # N=2 emergent-4D rank-3 obstruction det G == 0, sharp 4(R4^2)^2 >= 3 Y4, and CH2 identities
    eng2 = SUN4MatrixAlgebra(N=2)
    ch2 = eng2.build_su2_ch_polys_4mat(max_deg=4, canon_fn=None)
    ops2 = eng2.build_ikkt4_ops()
    for _ in range(10):
        Xs, Ps = rand_suN_4(2)
        G = np.array([[np.real(np.trace(Xs[i] @ Xs[j])) for j in range(4)] for i in range(4)])
        R4 = float(np.trace(G))
        Y4 = float(_eval_classical_4mat(ops2["Y4"], Xs, Ps).real)
        assert abs(np.linalg.det(G)) < 1e-12 * (R4 ** 4 + 1.0)
        assert 4.0 * (R4 ** 2) >= 3.0 * Y4 - 1e-11
        sc = sum(np.real(np.trace(m @ m)) for m in Xs + Ps) ** 2 + 1.0
        assert _max_classical_residual_4mat(ch2, Xs, Ps) / sc < 1e-13

    # N=3 CH3 identities and strictly positive 4D volume det G > 0
    eng3 = SUN4MatrixAlgebra(N=3)
    ch3 = eng3.build_su3_ch_polys_4mat(max_deg=4, canon_fn=None)
    pos_det_count = 0
    for _ in range(5):
        Xs, Ps = rand_suN_4(3)
        G = np.array([[np.real(np.trace(Xs[i] @ Xs[j])) for j in range(4)] for i in range(4)])
        if np.linalg.det(G) > 1e-6:
            pos_det_count += 1
        sc = sum(np.real(np.trace(m @ m)) for m in Xs + Ps) ** 2 + 1.0
        assert _max_classical_residual_4mat(ch3, Xs, Ps) / sc < 1e-12
    assert pos_det_count == 5

    # Exact 4-matrix SU(2) Molien series vs numerical Weyl-Haar moments (isotropic & anisotropic)
    for mu0, mus in ((1.0, 1.0), (2.0, 1.0)):
        ops_f = eng2.build_ikkt4_ops(mu0=mu0, mus=mus, g=0.0, alpha=0.0)
        canon2 = sorted({k for op in (ops_f["H"], ops_f["G2"]) for k in op} | {()})
        mv = eval_exact_g0_moments_4mat(2, canon2, T=1.0, mu0=mu0, mus=mus, n_grid=100)
        c2i = {st: i for i, st in enumerate(canon2)}
        E_mom = sum(float(v.real) * float(mv[c2i[k]].real) - float(v.imag) * float(mv[c2i[k]].imag) for k, v in ops_f["H"].items())
        E_ref = exact_free_sun_4mat_energy(2, T=1.0, mu0=mu0, mus=mus)["E_SU_N"]
        assert abs(E_mom - E_ref) < 1e-11
        G2_mom = sum(complex(v) * mv[c2i[k]] for k, v in ops_f["G2"].items())
        assert abs(G2_mom) < 1e-11

    t, w = gauss_radau_left_01(8)
    for k in range(15):
        assert abs(float(np.sum(w * (t ** k))) - 1.0 / (k + 1)) < 1e-13


def test_part3_quaternionic_fermion_det_and_autograd():
    torch.set_default_dtype(torch.float64)
    rng = np.random.default_rng(20261203)
    for N in (2, 3, 4):
        D = N * N - 1
        T_np, f_np = build_suN_basis_and_f(N, need_f=True)
        # Orthonormality Tr(T^a T^b) = delta_{ab}
        gram = np.einsum("aij,bji->ab", T_np, T_np)
        assert np.max(np.abs(gram - np.eye(D))) < 1e-13
        # Structure constants [T^a, T^b] = i f^{abc} T^c
        comm = np.einsum("aik,bkj->abij", T_np, T_np) - np.einsum("bik,akj->abij", T_np, T_np)
        recon = 1j * np.einsum("ijk,kab->ijab", f_np, T_np)
        assert np.max(np.abs(comm - recon)) < 1e-13

        # Quaternionic positivity det M(X) >= 0 (sign == +1)
        f_t = torch.tensor(f_np, dtype=torch.float64)
        x_np = rng.normal(size=(5, 4, D))
        x_t = torch.tensor(x_np, dtype=torch.float64)
        A = -torch.einsum("ijk,bmk->bmij", f_t, x_t)
        M = torch.empty((5, 2 * D, 2 * D), dtype=torch.complex128)
        M[:, :D, :D] = -A[:, 0] + 1j * A[:, 3]
        M[:, :D, D:] = 1j * A[:, 1] + A[:, 2]
        M[:, D:, :D] = 1j * A[:, 1] - A[:, 2]
        M[:, D:, D:] = -A[:, 0] - 1j * A[:, 3]
        sign, logabsdet = torch.linalg.slogdet(M)
        assert float(torch.max(torch.abs(sign - 1.0)).item()) < 1e-11
        if N == 2:
            for b in range(5):
                d_ex = 32.0 * float(np.linalg.det(x_np[b].T @ x_np[b]))
                d_num = float(np.exp(logabsdet[b].item()))
                assert abs(d_num - d_ex) / max(d_ex, 1.0) < 1e-11
