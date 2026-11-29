#!/usr/bin/env python3
"""Comprehensive unit test suite (including negative tamper checks) for B1-GPU and A3.

Run:
  /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 -B test_a3_b1.py
"""
from __future__ import annotations

import json
import math
import sys
import unittest
from pathlib import Path

import numpy as np
import torch
from scipy.special import sph_harm_y, spherical_jn

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import modal_cavity_adversarial as B1
import ir_cavity_einstein_scaling as A3

torch.set_default_dtype(torch.float64)


class TrackA3B1Tests(unittest.TestCase):
    # =========================================================================
    # B1-GPU Tests (3D Ball Basis, 24 TT Modes, Frechet Exp, Gradients, York, Mixed q,p)
    # =========================================================================
    def test_01_b1_3d_ball_basis_and_24_dirichlet_tt_modes(self):
        # Negative check: azimuthal aliasing MUST raise ValueError when Qph < 2*L_cap + 2
        with self.assertRaises(ValueError):
            B1.build_3d_ball_basis(D_max=10, Qr=16, Qth=16, Qph=18, L_cap=10)

        basis = B1.build_3d_ball_basis(D_max=10, Qr=18, Qth=16, Qph=20, L_cap=8)
        self.assertLess(basis["orth_err"], 1e-12)
        modes = B1.build_dirichlet_tt_modes(basis["pts"], basis["W"], include_j3=True)
        self.assertEqual(modes["n_modes"], 24)
        self.assertLess(modes["checks"]["gram_orth_err"], 1e-12)
        self.assertLess(modes["checks"]["max_tr"], 1e-13)
        self.assertLess(modes["checks"]["max_div"], 1e-12)
        self.assertLess(modes["checks"]["max_bdy"], 1e-13)
        # Mode 0 (E2_m0) and Mode 5 (B2_m0) MUST match cavity_ray_check.py's exact L2 normalizations!
        self.assertAlmostEqual(modes["scales"][0], 0.0026856304763761903, places=10)
        self.assertAlmostEqual(modes["scales"][5], 0.0003217612503613135, places=10)

        solver = B1.CavityLichnerowiczSolver(basis, modes, device="cpu")
        flat = solver.solve_p0_batch(torch.zeros((1, 24)), mu_only=False)
        self.assertLess(abs(float(flat["mu1"][0].item()) - math.pi ** 2), 1e-11)
        self.assertLess(abs(float(flat["H_weak"][0].item())), 1e-12)

    def test_02_b1_frechet_exp_and_hellmann_feynman_gradients(self):
        basis = B1.build_3d_ball_basis(D_max=8, Qr=14, Qth=12, Qph=18, L_cap=6)
        modes = B1.build_dirichlet_tt_modes(basis["pts"], basis["W"], include_j3=True)
        solver = B1.CavityLichnerowiczSolver(basis, modes, device="cpu")

        # Compare adaptive 3x3 scaling-and-squaring Frechet exp against exact eigh Loewner at generic + degenerate q=0!
        q_test = torch.zeros((2, 24))
        q_test[1, 0] = 0.7; q_test[1, 5] = -0.5; q_test[1, 10] = 0.4; q_test[1, 18] = -0.3
        gi, I1, I2, D = solver.metric_invariants_loewner(q_test)
        # Independent eigh reference on q_test[1]:
        Q = torch.einsum("cm,mqij->cqij", q_test, solver.E)
        dQ = torch.einsum("cm,mqkij->cqkij", q_test, solver.dE)
        w, V = torch.linalg.eigh(Q)
        gi_ref = torch.einsum("cqik,cqk,cqjk->cqij", V, torch.exp(-w), V)
        w_m = 0.5 * (w[..., :, None] + w[..., None, :])
        w_d = 0.5 * (w[..., :, None] - w[..., None, :])
        shc = B1._sinhc_torch(w_d)
        L_neg = -torch.exp(-w_m) * shc
        M_A = torch.exp(-w_d) * shc
        Vt = V.transpose(-1, -2).unsqueeze(2); Vu = V.unsqueeze(2)
        dQ_t = torch.matmul(torch.matmul(Vt, dQ), Vu)
        dgi_ref = torch.matmul(torch.matmul(Vu, L_neg.unsqueeze(2) * dQ_t), Vt)
        A_ref = torch.matmul(torch.matmul(Vu, M_A.unsqueeze(2) * dQ_t), Vt)
        I1_ref = torch.sum(gi_ref * torch.einsum("cqiln,cqjnl->cqij", A_ref, A_ref), dim=(-2, -1))
        I2_ref = torch.sum(gi_ref * torch.einsum("cqilm,cqlin->cqmn", A_ref, A_ref), dim=(-2, -1))
        D_ref = torch.einsum("cqjij->cqi", dgi_ref)
        self.assertLess(float(torch.max(torch.abs(gi - gi_ref)).item()), 1e-12)
        self.assertLess(float(torch.max(torch.abs(I1 - I1_ref)).item()) / max(1.0, float(torch.max(torch.abs(I1_ref)).item())), 1e-12)
        self.assertLess(float(torch.max(torch.abs(I2 - I2_ref)).item()) / max(1.0, float(torch.max(torch.abs(I2_ref)).item())), 1e-12)
        self.assertLess(float(torch.max(torch.abs(D - D_ref)).item()) / max(1.0, float(torch.max(torch.abs(D_ref)).item())), 1e-12)

        # Verify exact Hellmann-Feynman gradients vs central FD AND zero NaN at degenerate q=0!
        _, _, _, g_h0 = solver.value_and_grad_p0(q_test[:1], target="H_weak")
        _, _, _, g_m0 = solver.value_and_grad_p0(q_test[:1], target="mu1")
        self.assertTrue(bool(torch.all(torch.isfinite(g_h0))))
        self.assertTrue(bool(torch.all(torch.isfinite(g_m0))))
        self.assertLess(float(torch.max(torch.abs(g_h0)).item()), 1e-12)  # dH/dq|_{q=0} == 0!

        _, _, _, g_h = solver.value_and_grad_p0(q_test[1:], target="H_weak")
        _, _, _, g_m = solver.value_and_grad_p0(q_test[1:], target="mu1")
        eps = 1e-6
        for ci in (0, 5, 10, 18):
            qp = q_test[1:].clone(); qp[0, ci] += eps
            qm = q_test[1:].clone(); qm[0, ci] -= eps
            rp = solver.solve_p0_batch(qp); rm = solver.solve_p0_batch(qm)
            gh_fd = float((rp["H_weak"][0] - rm["H_weak"][0]).item()) / (2.0 * eps)
            gm_fd = float((rp["mu1"][0] - rm["mu1"][0]).item()) / (2.0 * eps)
            self.assertLess(abs(float(g_h[0, ci].item()) - gh_fd) / max(1e-8, abs(gh_fd)), 1e-7)
            self.assertLess(abs(float(g_m[0, ci].item()) - gm_fd) / max(1e-8, abs(gm_fd)), 1e-7)

        # Check fast_pd Cholesky sign matches eigvalsh on Yamabe-positive vs Yamabe-negative points:
        q_chk = torch.zeros((2, 24)); q_chk[0, 0] = 1.0; q_chk[1, 0] = 2.0
        r_ev = solver.solve_p0_batch(q_chk, fast_pd=False)
        r_ch = solver.solve_p0_batch(q_chk, fast_pd=True)
        self.assertTrue(bool(r_ev["mu1"][0] > 0) and bool(r_ch["is_pd"][0]))
        self.assertTrue(bool(r_ev["mu1"][1] < 0) and (not bool(r_ch["is_pd"][1])))

    def test_03_b1_single_mode_accuracy_and_negative_potential_tamper(self):
        basis = B1.build_3d_ball_basis(D_max=12, Qr=22, Qth=18, Qph=24, L_cap=10)
        modes = B1.build_dirichlet_tt_modes(basis["pts"], basis["W"], include_j3=False)
        solver = B1.CavityLichnerowiczSolver(basis, modes, device="cpu")

        # Validate E+, B+, B- against cavity_ray_check.py (< 1e-3) and exact B+ == -B- symmetry:
        dirs = np.zeros((3, 10))
        dirs[0, 0] = +1.0; dirs[1, 5] = +1.0; dirs[2, 5] = -1.0
        rays = solver.find_rays_batched(dirs, batch_size=3, n_bisect=18)
        self.assertLess(abs(rays["lam_BY"][0] - 1.1506508711) / 1.1506508711, 5e-4)
        self.assertLess(abs(rays["lam_crit"][0] - 1.6564519863) / 1.6564519863, 1e-3)
        self.assertLess(abs(rays["lam_BY"][1] - 1.2146686399) / 1.2146686399, 5e-4)
        self.assertLess(abs(rays["lam_BY"][1] - rays["lam_BY"][2]), 1e-10)
        self.assertLess(abs(rays["lam_crit"][1] - rays["lam_crit"][2]), 1e-10)

        # NEGATIVE TAMPER CHECK: mutating or zeroing scalar curvature potential MUST break H_BY & Yamabe crossing!
        q_ep = torch.zeros((1, 10)); q_ep[0, 0] = 1.15065
        h_clean = float(solver.solve_p0_batch(q_ep, tweak_pot=1.0)["H_weak"][0].item())
        h_bad = float(solver.solve_p0_batch(q_ep, tweak_pot=1.15)["H_weak"][0].item())
        self.assertGreater(abs(h_bad - h_clean) / abs(h_clean), 0.15)
        q_past = torch.zeros((1, 10)); q_past[0, 0] = 2.2  # strictly past E+ lam_crit = 1.656
        mu_true = float(solver.solve_p0_batch(q_past, mu_only=True, tweak_pot=1.0)["mu1"][0].item())
        mu_nopot = float(solver.solve_p0_batch(q_past, mu_only=True, tweak_pot=0.0)["mu1"][0].item())
        self.assertLess(mu_true, 0.0)
        self.assertGreater(mu_nopot, 1.0)  # without potential, Yamabe crossing vanishes!

    def test_04_b1_mixed_qp_york_gram_and_monotonicity(self):
        basis = B1.build_3d_ball_basis(D_max=8, Qr=16, Qth=14, Qph=18, L_cap=6)
        modes = B1.build_dirichlet_tt_modes(basis["pts"], basis["W"], include_j3=True)
        solver = B1.CavityLichnerowiczSolver(basis, modes, device="cpu")
        york_b = B1.build_3d_ball_basis(D_max=6, Qr=16, Qth=14, Qph=18, L_cap=6)

        # Flat q=0: exact G(0) == I_10 and W == 0!
        yk0 = solver.solve_york_gram(np.zeros(24), n_modes_sub=10, york_basis=york_b)
        self.assertLess(float(torch.max(torch.abs(yk0["G"] - torch.eye(10))).item()), 1e-11)
        self.assertLess(yk0["W_norm"], 1e-11)

        # Nonzero mixed j=2+3 q: York Gram is SPD, orthogonal, nonlinear Lichnerowicz converges & strictly increases with |p|!
        qv = np.zeros(24); qv[0] = 0.55; qv[5] = -0.35; qv[10] = 0.25
        yk = solver.solve_york_gram(qv, n_modes_sub=10, york_basis=york_b)
        self.assertGreater(yk["g_min"], 0.1)
        self.assertLess(yk["york_orth_res"], 1e-12)
        p0 = solver.solve_mixed_qp(qv, np.zeros(10), yk)
        p2 = solver.solve_mixed_qp(qv, np.array([2.0, -1.0] + [0.0] * 8), yk)
        p8 = solver.solve_mixed_qp(qv, np.array([8.0, -4.0] + [0.0] * 8), yk)
        self.assertTrue(p0["converged"] and p2["converged"] and p8["converged"])
        self.assertGreater(p2["H_weak_vol"], p0["H_weak_vol"])
        self.assertGreater(p8["H_weak_vol"], p2["H_weak_vol"])
        self.assertGreater(p8["psi_min"], 1.0)

        # NEGATIVE TAMPER CHECK: substituting flat G=I instead of curved York Gram G(q) MUST measurably change H_BY(q, p)!
        yk_tampered = dict(yk, G=torch.eye(10, dtype=torch.float64))
        p8_bad = solver.solve_mixed_qp(qv, np.array([8.0, -4.0] + [0.0] * 8), yk_tampered)
        self.assertGreater(abs(p8_bad["H_weak_vol"] - p8["H_weak_vol"]) / p8["H_weak_vol"], 0.01)

    # =========================================================================
    # A3 Tests (Dirichlet-Bessel TT Eigenmodes, H6 Leakage, Linear Scaling, Wavepacket KLT)
    # =========================================================================
    def test_05_a3_dirichlet_bessel_tt_eigenmodes_and_negative_bc_tamper(self):
        R = 2.5
        r, wr = A3.composite_gl_grid(R, n_panels=6, panel_order=32)
        for j in (2, 3, 4, 6):
            for P in ("E", "B"):
                bd = A3.build_dirichlet_bessel_tt_radial(j, P, 8, R, r, wr)
                self.assertLess(bd["orth_err"], 1e-13)
                # Verify boundary vanishing at r = R:
                # Re-evaluate at r = R directly:
                ks, Ls, amps = bd["ks"], bd["Ls"], bd["amps"]
                for k in ks:
                    zR = k * R
                    if P == "B":
                        self.assertLess(abs(spherical_jn(j + 1, zR)), 1e-13)
                    else:
                        self.assertLess(abs(spherical_jn(j + 2, zR)), 1e-13)
                # Verify H^1 orthogonality via numerical derivative on r grid:
                # Check exact eigenvalue ratio <h_n, (-Delta) h_n> via k-space Parseval on wide k_grid?
                # Even sharper: check directly using analytical derivatives at r_c!
                k_test = ks[0]
                # Check 3D Cartesian tr=0 and div=0 of the full-Dirichlet mode (INCLUDING the York-harmonic subtraction!):
                chi2 = A3._spin2_basis_tensors()
                def _eval_3d_mode(x_vec):
                    rad = math.sqrt(float(np.dot(x_vec, x_vec)))
                    th = math.acos(x_vec[2] / rad)
                    ph = math.atan2(x_vec[1], x_vec[0])
                    s = rad / R; z = k_test * rad; zR = k_test * R
                    if P == "B":
                        fs = [amps[0] * (spherical_jn(j - 1, z) - spherical_jn(j - 1, zR) * (s ** (j - 1))),
                              amps[1] * spherical_jn(j + 1, z)]
                    else:
                        bm2, b0, bp2 = float(amps[0]), float(amps[1]), float(amps[2])
                        beta = -0.5 * (2 * j + 1.0) * (bm2 / b0)
                        a2 = b0 * float(spherical_jn(j, zR))
                        a1 = bm2 * float(spherical_jn(j - 2, zR)) - a2 * beta
                        fs = [bm2 * spherical_jn(j - 2, z) - a2 * beta * (s ** j) - a1 * (s ** (j - 2)),
                              b0 * (spherical_jn(j, z) - float(spherical_jn(j, zR)) * (s ** j)),
                              bp2 * spherical_jn(j + 2, z)]
                    T = np.zeros((3, 3), dtype=complex)
                    for L, f_val in zip(Ls, fs):
                        TL = np.zeros((3, 3), dtype=complex)
                        for ms in range(-2, 3):
                            ml = 1 - ms
                            if abs(ml) <= L:
                                TL += A3.cg_coeff(L, ml, 2, ms, j, 1) * sph_harm_y(L, ml, th, ph) * chi2[ms]
                        T += f_val * TL
                    return T
                pt = np.array([0.7, -0.5, 0.9])
                T0 = _eval_3d_mode(pt)
                nrm0 = np.linalg.norm(T0)
                self.assertLess(abs(np.trace(T0)) / nrm0, 1e-14)
                eps = 1e-6
                div = np.zeros(3, dtype=complex)
                for ax in range(3):
                    dp = np.zeros(3); dp[ax] = eps
                    div += ((_eval_3d_mode(pt + dp) - _eval_3d_mode(pt - dp)) / (2 * eps))[ax, :]
                self.assertLess(np.linalg.norm(div) / nrm0, 1e-8)
                # Check boundary vanishing at r = R in 3D:
                pt_bdy = R * pt / np.linalg.norm(pt)
                self.assertLess(np.linalg.norm(_eval_3d_mode(pt_bdy)) / nrm0, 1e-13)

        # NEGATIVE TAMPER CHECK: omitting the r^{j-1} harmonic subtraction on B-mode MUST violate boundary=0 & L2-orthogonality!
        ks_b = np.array(A3.spherical_bessel_zeros(3, 4)) / R
        _, amps_b = A3.tt_orbital_weights(2, "B")
        bad_modes = np.zeros((4, 2, r.size))
        for idx, k in enumerate(ks_b):
            f0 = amps_b[0] * spherical_jn(1, k * r)  # TAMPER: dropped harmonic subtraction!
            f1 = amps_b[1] * spherical_jn(3, k * r)
            nrm = math.sqrt(float(np.sum((f0 * f0 + f1 * f1) * r * r * wr)))
            bad_modes[idx, 0] = f0 / nrm; bad_modes[idx, 1] = f1 / nrm
        G_bad = np.einsum("acr,bcr,r->ab", bad_modes, bad_modes, r * r * wr)
        self.assertGreater(float(np.max(np.abs(G_bad - np.eye(4)))), 1e-2)

    def test_06_a3a_h6_leakage_reproduction_closure_and_monotonicity(self):
        a3a = A3.run_part_a3a_h6_leakage(N_vals=(3, 5, 7), K_vals=(1, 2, 4, 8, 16), cavity_radii=(6.0,), probe_names=("E2_pure",))
        pr = a3a["probes"]["E2_pure"]
        # Reproduces eb35649 N=3, K=1 leakage (~0.720 vs 48^3 periodic box 0.721)
        self.assertLess(pr["eb35649_rel_diff"], 2e-3)
        # Exact angular closure at N=7 (j>=7 carries < 1e-12):
        self.assertLess(pr["angular_leak_j7_j8"], 1e-12)
        self.assertGreater(pr["angular_weights_by_j"]["4"], 1e-3)
        self.assertGreater(pr["angular_weights_by_j"]["6"], 1e-4)
        # Strict monotone decrease in K at N=7 in ALL three bases!
        for bkey in ("paper2_p2", "ir_regular"):
            vals = [r["leakage_ratio"] for r in pr[bkey] if r["N"] == 7]
            for lo, hi in zip(vals, vals[1:]):
                self.assertGreater(lo, hi)
        vals_cav = [r["leakage_ratio_cavity"] for r in pr["dirichlet_bessel"]["R=6.0"]["rows"] if r["N"] == 7]
        for lo, hi in zip(vals_cav, vals_cav[1:]):
            self.assertGreater(lo, hi)

    def test_07_a3b1_cavity_linear_scaling_and_wall_reflection(self):
        a3b1 = A3.run_part_a3b1_linear_radial_scaling(R_values=(10.0, 14.0, 18.0))
        e2d = a3b1["channels"]["E2_displacement"]
        # Cavity scaling is strictly linear (R^2 > 0.995) and beats Laguerre at T_free=12:
        self.assertGreater(e2d["cavity_scaling_1e2_vs_R"]["linear_r2"], 0.995)
        k_cav_t12 = next(r["K_min_1e2"] for r in e2d["cavity_bessel_rows"] if r["T_free"] == 12.0)
        k_lag_t12 = next(r["K_min_1e2"] for r in e2d["laguerre_rows"] if r["T_free"] == 12.0)
        self.assertLess(k_cav_t12, 0.5 * k_lag_t12)
        # Reflection check: pre-reflection error < 2e-3, post-reflection error jumps > 1.0 (wall is real!)
        rc = e2d["reflection_check"]
        self.assertLess(rc["max_err_pre_reflection_t_le_7"], 2e-3)
        self.assertGreater(rc["max_err_post_reflection_t_12_to_18"], 1.0)

    def test_08_a3b2_wavepacket_klt_and_negative_vertex_tamper(self):
        res = A3.run_part_a3b2_wavepacket_klt(sigmas=(0.25,), N_vals=(4, 8, 16, 24), K_vals=(4, 8, 16))
        self.assertLess(res["plane_wave_max_klt_err"], 1e-12)
        s0 = res["by_sigma"]["sigma=0.25"]
        self.assertLess(s0["j_max_closure_rel_err"], 1e-3)
        # Finite-(N,K) errors drop sharply from (4,4) to (16,16) in BOTH bases:
        for bkey in ("ir_regular_laguerre", "dirichlet_bessel_cavity"):
            rows = s0[bkey]["rows"]
            e_lo = next(r["mhv_rel_err_vs_wp_cont"] for r in rows if r["N"] == 4 and r["K"] == 4)
            e_hi = next(r["mhv_rel_err_vs_wp_cont"] for r in rows if r["N"] == 16 and r["K"] == 16)
            hv_hi = next(r["hv_leak_ratio"] for r in rows if r["N"] == 16 and r["K"] == 16)
            self.assertGreater(e_lo, 0.1)
            self.assertLess(e_hi, 1e-3)
            self.assertLess(hv_hi, 1e-3)

        # NEGATIVE TAMPER CHECK: perturbing quartic contact vertex V4 by 20% MUST destroy KLT & wavepacket MHV/HV matching!
        bad = A3.run_part_a3b2_wavepacket_klt(sigmas=(0.25,), N_vals=(16,), K_vals=(16,), tweak_v4=1.20)
        self.assertGreater(bad["plane_wave_max_klt_err"], 0.15)  # ~19.6% vs 2.6e-15 untampered
        bad_row = bad["by_sigma"]["sigma=0.25"]["ir_regular_laguerre"]["rows"][0]
        self.assertGreater(bad_row["mhv_rel_err_vs_klt"], 0.15)
        self.assertGreater(bad_row["hv_leak_ratio"], hv_hi)

    def test_09_saved_production_results_integrity(self):
        b1_path = HERE / "results_b1_gpu.json"
        a3_path = HERE / "results_a3.json"
        self.assertTrue(b1_path.is_file(), "results_b1_gpu.json must exist")
        self.assertTrue(a3_path.is_file(), "results_a3.json must exist")
        b1 = json.loads(b1_path.read_text(encoding="utf-8"))
        self.assertEqual(b1["schema"], "b1-gpu-cavity-adversarial-v1")
        self.assertIn(b1["verdict"], ("PASS", "FALSIFY"))
        self.assertLess(b1["validation_fine"]["max_rel_err_lam_BY_vs_ultrafine"], 1e-4)
        self.assertGreaterEqual(b1["summary"]["total_rays_evaluated"], 2000)
        self.assertTrue(b1["campaign5_mixed_qp"]["all_york_gram_spd"])
        self.assertFalse(b1["campaign5_mixed_qp"]["any_monotonicity_violation"])
        a3 = json.loads(a3_path.read_text(encoding="utf-8"))
        self.assertEqual(a3["schema"], "a3-ir-cavity-einstein-scaling-v1")
        self.assertEqual(a3["smoke"], False)
        self.assertEqual(a3["summary"]["overall_verdict"], "PASS")
        self.assertLess(a3["part_a3b2_wavepacket_klt"]["plane_wave_max_klt_err"], 1e-12)


if __name__ == "__main__":
    unittest.main(verbosity=2)
