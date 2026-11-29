#!/usr/bin/env python3
"""Fast Local CPU Unittest Suite for Worker 10 Red-Team Audit (redteam_oneloop.py).

Rules & Guarantees:
  - 100% local CPU execution, 0 Modal launches, 0 skipped tests, 0 relaxed tolerances.
  - Strictly read-only with respect to Worker 6 and Paper II directories.
  - Independently reproduces and asserts every major red-team finding (zero-circularity
    PV scope, 15-block combinatorics & 1PR signs, O(m_IR^2 Lambda^4) UV-IR mixing,
    CM-frame +1/r^4 double Coulomb pinch, collinear-clustered scalar-box control,
    spatial_tt_pol CM crash, sec2/sec4/sec1 cut bugs, self-energy Sigma_PP omission,
    H_6 Ito factor-of-i bug & 3D integral vs RMS, measure det M(q)^{-1/2} absorption,
    and saved JSON consistency).
"""

from __future__ import annotations

import json
import math
import sys
import unittest
from pathlib import Path

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE
W6_DIR = HERE
PAPER2_VERIF = HERE.parent
PAPER2_QB = PAPER2_VERIF / "quantum_bridge"
for _p in (str(HERE), str(PAPER2_VERIF), str(PAPER2_QB)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import redteam_oneloop as rt  # noqa: E402
import oneloop_4pt_amplitude as amp  # noqa: E402
import phase_space_loop as psl  # noqa: E402


class TestRedTeamOneLoop(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        torch.set_num_threads(1)
        cls.w6_json = json.loads((W6_DIR / "results_oneloop.json").read_text())
        bk = cls.w6_json["benchmark_kinematics"]
        cls.p4_bench = amp.make_4pt_kinematics(
            bk["E"], bk["theta"], bk["phi"], tuple(bk["euler"]), tuple(bk["boost"])
        )
        cls.tree_bench = amp.klt_einstein_m4_mhv(cls.p4_bench, (0, 1))
        cls.p4_cm = amp.make_4pt_kinematics(
            bk["E"], bk["theta"], bk["phi"], tuple(bk["euler"]), (0.0, 0.0, 0.0)
        )
        cls.tree_cm = amp.klt_einstein_m4_mhv(cls.p4_cm, (0, 1))

    def test_01_pv_4d_zero_adm_calls_dead_param_and_indep_eval(self) -> None:
        """Audit 1: eval_all_plus_pv_4d_direct_loop calls ZERO ADM vertices, honors
        Lambda_uv_ratio (while defaulting to None/inf), and matches independent simplex/4D-TOPT/analytic."""
        a1 = rt.audit_01_pv_4d_scope_and_independent_eval(self.p4_bench)
        self.assertFalse(a1["uses_adm_vertices"])
        self.assertEqual(a1["adm_vertex_calls_in_w6_pv_fn"], [])
        self.assertTrue(a1["Lambda_uv_ratio_param_used_in_body"])
        pv_fin = amp.eval_all_plus_pv_4d_direct_loop(
            self.p4_bench, [20.0], Lambda_uv_ratio=12.0, n_rad=16, n_theta=6, n_phi=10
        )
        self.assertGreater(pv_fin["pv_scan"][0]["rel_err_direct_4d_vs_dimreg"], 100.0)
        self.assertEqual(a1["exact_pv_coefficients"], ["-3/2", "3/5", "-1/10"])
        self.assertEqual(a1["sum_c_r8_exact"], "-504")
        self.assertEqual(a1["sum_c_inv_r2_exact"], "-49/36")
        self.assertAlmostEqual(a1["analytic_leading_rel_err_times_Mpv2"], 0.43076923076923, places=6)

        row80 = [r for r in a1["indep_pv_scan"] if r["M_pv"] == 80.0][0]
        self.assertLess(row80["indep_simplex_rel_err_vs_dimreg"], 1e-4)
        self.assertLess(row80["indep_direct_4d_rel_err_vs_dimreg"], 1e-4)
        self.assertLess(row80["indep_direct_vs_simplex_rel_err"], 1e-5)
        self.assertLess(
            abs(row80["indep_simplex_rel_err_vs_dimreg"] - row80["analytic_leading_O_invM2_rel_err"])
            / row80["analytic_leading_O_invM2_rel_err"],
            0.01,
        )
        # Finite Lambda_uv_ratio=12 boundary error must be > 100 (313.8 -> 31,380%)
        tail12 = [r for r in a1["finite_Lambda_uv_boundary_errors"] if r["Lambda_uv_ratio"] == 12.0][0]
        self.assertGreater(tail12["exact_3box_boundary_rel_err"], 100.0)

    def test_02_combinatorics_15block_wick_1pr_signs_and_hermiticity(self) -> None:
        """Audit 2: Independent ordered partitions, 15-block Wick check, 1PR signs,
        real-polarization Hermiticity, Dunbar-Norridge limits, and cube/sphere ratio."""
        a2 = rt.audit_02_combinatorics_signs_and_cutkosky(self.p4_bench)
        self.assertTrue(a2["w6_cyclic_tables_exact_match"])
        self.assertLess(a2["indep_15block_4pt_wick_rel_err"], 1e-13)
        self.assertLess(a2["indep_3pt_1pr_signs_rel_err"], 1e-13)
        self.assertLess(a2["indep_2pt_self_energy_signs_rel_err"], 1e-13)
        self.assertTrue(a2["paper2_loop_kernel_controls_passed"])
        for k, val in a2["real_polarization_hermiticity_max_re"].items():
            self.assertLess(val, 1e-13, msg=f"Hermiticity failed on {k}: {val}")
        dn = a2["dunbar_norridge_symbolic"]
        self.assertTrue(dn["A2_even_under_tu_swap"])
        self.assertTrue(dn["A1_odd_under_tu_swap"])
        self.assertEqual(dn["donoghue_limit_A2_over_t"], "-4")
        self.assertEqual(dn["donoghue_limit_A1_over_t"], "-87/10")
        self.assertAlmostEqual(a2["cube_vs_sphere_4th_moment_ratio"], 2.446127, places=4)

    def test_03_uv_ir_mixing_m2_lambda4_and_4pt_fit_collinearity(self) -> None:
        """Audit 3a/3b: Direct UV-shell [4, Lambda] O(m_IR^2 Lambda^4) UV-IR mixing and
        Vandermonde collinearity / omitted-1/Lambda^2 bias of W6's 4-point fit."""
        zg, wz = np.polynomial.legendre.leggauss(6)
        phis = (np.arange(12) + 0.5) * (2.0 * math.pi / 12)
        Z, PH = np.meshgrid(zg, phis, indexing="ij")
        W_u = np.broadcast_to(wz[:, None] * (2.0 * math.pi / 12), Z.shape).reshape(-1)
        ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
        n_u = np.stack([(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1)
        xr, wr = np.polynomial.legendre.leggauss(10)
        dm2 = 0.10**2 - 0.015**2

        d_vals = {}
        for lam in (8.0, 16.0):
            t_r = 0.5 * (xr + 1.0)
            wt_r = 0.5 * wr
            lr = math.log(lam / 4.0)
            r_n = 4.0 * np.exp(lr * t_r)
            w_n = r_n * lr * wt_r
            w3d = (w_n[None, :] * (r_n[None, :] ** 2) * W_u[:, None] / ((2.0 * math.pi) ** 3)).reshape(-1)
            l_pts = (r_n[None, :, None] * n_u[:, None, :]).reshape(-1, 3)
            lt = torch.tensor(l_pts, dtype=torch.float64)
            wt = torch.tensor(w3d, dtype=torch.complex128)
            outs = {}
            for mv in (0.10, 0.015):
                ev = amp.ADMOneLoop4PtEvaluator(self.p4_bench, (-2, -2, +2, +2), m_ir=mv)
                with torch.no_grad():
                    o = ev.eval_integrand_batch(lt, reg_type="modal_ball", cutoff=lam, eps=0.0)
                outs[mv] = {k: complex((wt * o[k]).sum().item()) / self.tree_bench for k in ("total_h3_h4", "triangle", "bubble")}
            d_vals[lam] = {k: float((outs[0.10][k] - outs[0.015][k]).real) for k in ("total_h3_h4", "triangle", "bubble")}

        # Must scale as O(m_IR^2 * Lambda^4), growing by ~13-16x from Lambda=8 to Lambda=16
        self.assertGreater(d_vals[16.0]["total_h3_h4"], 0.08)
        self.assertGreater(d_vals[16.0]["triangle"], 0.10)
        self.assertLess(d_vals[16.0]["bubble"], -0.025)
        ratio_8_to_16 = d_vals[16.0]["total_h3_h4"] / d_vals[8.0]["total_h3_h4"]
        self.assertGreater(ratio_8_to_16, 10.0)
        self.assertLess(ratio_8_to_16, 17.0)
        self.assertGreater(d_vals[16.0]["total_h3_h4"] / (dm2 * 16.0**4), 1.0e-4)

        # Vandermonde collinearity of W6's 4-point [8, 12, 16, 24] fit
        L4 = np.array([8.0, 12.0, 16.0, 24.0])
        A4 = np.column_stack([L4**4, L4**2, np.log(L4), np.ones_like(L4)])
        w4 = 1.0 / (L4**4)
        Aw4 = A4 * w4[:, None]
        self.assertGreater(float(np.linalg.cond(Aw4)), 2.0e6)
        bias_ln = float(-0.258987 * (np.linalg.pinv(Aw4) @ ((L4**-2) * w4))[2])
        self.assertAlmostEqual(bias_ln, 0.00975, places=3)

    def test_04_cm_coulomb_pinch_1_over_r4_vs_boosted_frame(self) -> None:
        """Audit 3c: Prove CM-frame pinched double instantaneous Coulomb-gauge pole
        (+1/r^4 -> +C/m_IR in t/u bubbles) and its splitting under a Lorentz boost."""
        zg, wz = np.polynomial.legendre.leggauss(6)
        ph = (np.arange(12) + 0.5) * (2.0 * math.pi / 12)
        Z, PH = np.meshgrid(zg, ph, indexing="ij")
        W = np.broadcast_to(wz[:, None] * (2.0 * math.pi / 12), Z.shape).reshape(-1)
        ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
        n = np.stack([(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1)
        inv2pi3 = 1.0 / ((2.0 * math.pi) ** 3)

        ev_cm = amp.ADMOneLoop4PtEvaluator(self.p4_cm, (-2, -2, +2, +2), m_ir=0.0)
        ev_bt = amp.ADMOneLoop4PtEvaluator(self.p4_bench, (-2, -2, +2, +2), m_ir=0.0)
        vk1_cm = -np.real(self.p4_cm[0][1:])
        vk1_bt = -np.real(self.p4_bench[0][1:])

        cm_bub = {}
        for r in (1e-2, 2e-3):
            pts = torch.tensor(vk1_cm[None, :] + r * n, dtype=torch.float64)
            wt = torch.tensor(0.5 * (r**3) * W * inv2pi3, dtype=torch.complex128)
            with torch.no_grad():
                o = ev_cm.eval_integrand_batch(pts, reg_type="none", cutoff=None)
            cm_bub[r] = float((complex((wt * o["bubble"]).sum().item()) / self.tree_cm).real)

        # In CM frame, C_soft_bubble grows inversely with r (1/r^4 pinch!)
        self.assertGreater(cm_bub[1e-2], 0.08)
        self.assertGreater(cm_bub[2e-3] / cm_bub[1e-2], 4.5)

        # In boosted frame, the double pinch splits and |C_soft_bubble| collapses by > 40,000x at r=5e-4
        pts_b = torch.tensor(vk1_bt[None, :] + 5e-4 * n, dtype=torch.float64)
        wt_b = torch.tensor(0.5 * (5e-4**3) * W * inv2pi3, dtype=torch.complex128)
        with torch.no_grad():
            o_b = ev_bt.eval_integrand_batch(pts_b, reg_type="none", cutoff=None)
        bt_bub = float((complex((wt_b * o_b["bubble"]).sum().item()) / self.tree_bench).real)
        self.assertLess(abs(bt_bub), 1e-4)

    def test_05_collinear_bump_s2_and_scalar_box_control(self) -> None:
        """Audit 3d: Independent C^inf local-bump S^2 quadrature integrates S^2 area to <1e-5 rel
        and recovers the exact covariant massive scalar box I_4(s, t; m_ir) to < 2%."""
        s_b, t_b, _ = amp.mandelstam_stu(self.p4_cm)
        ks_cm = [np.real(p[1:]) for p in self.p4_cm]
        n_sc, W_sc = rt.build_bump_collinear_s2(
            [k / np.linalg.norm(k) for k in ks_cm],
            n_bg_th=14, n_bg_ph=28, n_cap_lo=10, n_cap_hi=8, n_cap_ph=8,
            sigma2=0.08, s_mid=0.05, s_max=1.5, eps_s=1e-6,
        )
        self.assertLess(abs(float(W_sc.sum()) - 4.0 * math.pi) / (4.0 * math.pi), 1e-5)

        m_val = 0.04
        P_s4 = self.p4_cm[0] + self.p4_cm[1]
        rs = amp.exact_threshold_radius(n_sc, P_s4, m_val)
        dl = 0.25 * rs
        eps_r = 0.3 * m_val
        xl, wl = np.polynomial.legendre.leggauss(10)
        xp, wp = np.polynomial.legendre.leggauss(10)
        xu, wu = np.polynomial.legendre.leggauss(12)
        t_lo = 0.5 * (xl[None, :] + 1.0); wt_lo = 0.5 * wl[None, :]; a_lo = (rs - dl)[:, None]
        lf_lo = np.log(1.0 + a_lo / eps_r); r_lo = eps_r * (np.exp(lf_lo * t_lo) - 1.0); w_lo = lf_lo * (r_lo + eps_r) * wt_lo
        t_pv = 0.5 * (xp[None, :] + 1.0); wt_pv = 0.5 * wp[None, :]
        lf_pv = np.log(1.0 + dl[:, None] / eps_r); u_pv = eps_r * (np.exp(lf_pv * t_pv) - 1.0); w_pv = lf_pv * (u_pv + eps_r) * wt_pv
        a_uv = (rs + dl)[:, None]; t_uv = 0.5 * (xu[None, :] + 1.0); wt_uv = 0.5 * wu[None, :]
        lr_uv = np.log(200.0 / a_uv); r_uv = a_uv * np.exp(lr_uv * t_uv); w_uv = r_uv * lr_uv * wt_uv
        r_all = np.concatenate([r_lo, rs[:, None] - u_pv, rs[:, None] + u_pv, r_uv], axis=1)
        w_all = np.concatenate([w_lo, w_pv, w_pv, w_uv], axis=1)
        w3d = (w_all * (r_all**2) * W_sc[:, None] / ((2.0 * math.pi) ** 3)).reshape(-1)
        l_pts = (r_all[:, :, None] * n_sc[:, None, :]).reshape(-1, 3)

        E_sh = [0.0j]
        k_sh = [np.zeros(3, dtype=np.complex128)]
        for idx_o in (0, 1, 2):
            E_sh.append(E_sh[-1] + complex(self.p4_cm[idx_o][0]))
            k_sh.append(k_sh[-1] + np.asarray(self.p4_cm[idx_o][1:], dtype=np.complex128))
        q2s = [np.sum((l_pts + ks_[None, :]) ** 2, axis=-1) for ks_ in k_sh]
        v_st = ((-1j * (4.0 * math.pi) ** 2) * complex(np.sum(w3d * rt.indep_scalar_box_topt_vec(E_sh, q2s, m_val)))).real
        ex_st = (2.0 / (s_b * t_b)) * (math.log(s_b / (m_val**2)) * math.log(-t_b / (m_val**2)) - 0.5 * math.pi**2)
        self.assertLess(abs(v_st - ex_st) / abs(ex_st), 0.02)

    def test_06_modal_gating_and_spatial_tt_pol_cm_edge_case(self) -> None:
        """Audit 4a/4b: Local import cleanly gates Modal (no App/Image instantiated), and
        adaptive q_ref fixes spatial_tt_pol on unrotated CM kinematics."""
        import os
        import subprocess

        self.assertFalse(hasattr(amp, "app"))
        clean_env = {k: v for k, v in os.environ.items() if not k.startswith("MODAL_")}
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                f"import sys; sys.path.insert(0, {str(HERE)!r}); import oneloop_4pt_amplitude as a; assert not hasattr(a, 'app')",
            ],
            env=clean_env,
            capture_output=True,
            text=True,
            check=True,
        )
        self.assertEqual(proc.returncode, 0)
        p4_unrot = amp.make_4pt_kinematics(1.2, math.pi / 3.0, 0.0, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))
        E_pol, _ = amp.spatial_tt_pol(p4_unrot[0], -2)
        self.assertEqual(E_pol.shape, (3, 3))
        self.assertLess(abs(np.trace(E_pol)), 1e-12)
        self.assertLess(float(np.linalg.norm(E_pol @ p4_unrot[0][1:])), 1e-12)

    def test_07_sec2_sec4_sec1_cut_bugs_and_json_inconsistencies(self) -> None:
        """Audit 4c/5a: Prove sec4 Lambda=8 gaussian_modal cut damping (-1.27%),
        sec2 JSON missing cut (+0.3791i discrepancy), and sec1 all_plus Lambda=8 cut mismatch."""
        ev_m03 = amp.ADMOneLoop4PtEvaluator(self.p4_bench, (-2, -2, +2, +2), m_ir=0.03)
        r_g8 = amp.integrate_3d_modal_loop(
            ev_m03, cutoff=8.0, reg_type="gaussian_modal", skip_pv=True,
            n_theta_cut=16, n_phi_cut=32, batch_size=512,
        )
        r_b8 = amp.integrate_3d_modal_loop(
            ev_m03, cutoff=8.0, reg_type="modal_ball", skip_pv=True,
            n_theta_cut=16, n_phi_cut=32, batch_size=512,
        )
        im_g8 = float((r_g8["cut_complex"] / self.tree_bench).imag)
        im_b8 = float((r_b8["cut_complex"] / self.tree_bench).imag)
        shift = (im_g8 - im_b8) / im_b8
        self.assertLess(shift, -0.011)
        self.assertGreater(shift, -0.014)

        # sec2 JSON inconsistency
        g_scan = self.w6_json["mhv_channel"]["gaussian_modal_scan"]
        self.assertTrue(all(r["cut_parts"]["total_h3_h4"] == [0.0, 0.0] for r in g_scan))
        saved_c0_im = self.w6_json["mhv_channel"]["gaussian_modal_uv_fit_over_tree"]["coefficients"]["c0_finite"][1]
        Ls_g = [r["cutoff"] for r in g_scan]
        ys_json = [complex(*r["total_parts"]["total_h3_h4"]) / self.tree_bench for r in g_scan]
        fit_json = amp.fit_uv_expansion(Ls_g, ys_json)
        self.assertGreater(abs(saved_c0_im - fit_json["c0_complex"].imag), 0.37)

        # sec1 all_plus Lambda=8 nonzero cut vs [1..] zero
        ap_scan = self.w6_json["all_plus_channel"]["modal_ball_scan"]
        self.assertNotEqual(ap_scan[0]["cut_parts"]["total_h3_h4"], [0.0, 0.0])
        self.assertTrue(all(r["cut_parts"]["total_h3_h4"] == [0.0, 0.0] for r in ap_scan[1:]))

    def test_08_self_energy_omitted_sigma_pp_and_h6_ito_bug(self) -> None:
        """Audit 4d/4e: Prove omitted on-shell E_p^2 Sigma_PP (~ -8.5% at Lambda=4) and
        H_6 Ito factor-of-i bug + 3D-integrated ratio (~1.14%) << 10.70% pointwise RMS."""
        ev_se = amp.ADMOneLoop4PtEvaluator(self.p4_bench, (-2, -2, +2, +2), m_ir=0.05)
        p_ext = self.p4_bench[0]
        Q_p = torch.tensor(amp.spatial_tt_pol(p_ext, -2)[0], dtype=torch.complex128)
        Q_pm = Q_p.conj()
        E_p = complex(p_ext[0])
        P_p = -1j * E_p * Q_p
        P_pm = +1j * E_p * Q_pm
        kp = torch.tensor(p_ext[1:], dtype=torch.complex128)
        Z33 = torch.zeros((3, 3), dtype=torch.complex128)

        zg, wz = np.polynomial.legendre.leggauss(8)
        phis = (np.arange(16) + 0.5) * (2.0 * math.pi / 16)
        Z, PH = np.meshgrid(zg, phis, indexing="ij")
        W_ang = np.broadcast_to(wz[:, None] * (2.0 * math.pi / 16), Z.shape).reshape(-1)
        ST = np.sqrt(np.maximum(0.0, 1.0 - Z * Z))
        n_hat = np.stack([(ST * np.cos(PH)).reshape(-1), (ST * np.sin(PH)).reshape(-1), Z.reshape(-1)], axis=-1)
        xr, wr = np.polynomial.legendre.leggauss(10)
        r_n = 2.0 * (xr + 1.0); dr_n = 2.0 * wr
        w3d = (dr_n[None, :] * (r_n[None, :] ** 2) * W_ang[:, None] / ((2.0 * math.pi) ** 3)).reshape(-1)
        l_t = torch.tensor((r_n[None, :, None] * n_hat[:, None, :]).reshape(-1, 3), dtype=torch.float64)
        wt = torch.tensor(w3d, dtype=torch.complex128)
        with torch.no_grad():
            se_qq = ev_se.eval_self_energy_2pt_integrand(
                p_ext, -2, l_t, reg_type="modal_ball", cutoff=4.0, eps=1e-4, include_P_ext=False
            )
            se_full = ev_se.eval_self_energy_2pt_integrand(
                p_ext, -2, l_t, reg_type="modal_ball", cutoff=4.0, eps=1e-4, include_P_ext=True
            )
            q0 = l_t.to(torch.complex128)
            w0 = torch.sqrt((q0 * q0).sum(dim=-1) + 0.05**2)
            B0 = amp.tt_basis_batch(q0)
            B_pp = amp.eval_H4_block_batch(Z33, P_p, kp, Z33, P_pm, -kp, B0, q0, B0, -q0, m_ir_sq=0.05**2)
            pi_pp = (-0.5j) * amp.topt_trace_k1(w0, B_pp)
            tot_qq = complex((wt * se_qq["total"]).sum().item()).real
            tot_pp_indep = complex((wt * pi_pp).sum().item()).real
            tot_pp_cur = complex((wt * se_full["tadpole_pp"]).sum().item()).real
            tot_full_cur = complex((wt * se_full["total"]).sum().item()).real
        self.assertGreater(tot_qq, 0.50)
        self.assertLess(tot_pp_indep, -0.04)
        self.assertLess(abs(tot_pp_cur - tot_pp_indep) / abs(tot_pp_indep), 1e-13)
        self.assertLess(abs(tot_full_cur - (tot_qq + tot_pp_indep)) / abs(tot_qq), 1e-13)
        self.assertLess(tot_pp_indep / tot_qq, -0.075)

        # Verify curated amp.topt_trace_k1(ito_shift=0.5) restores real-polarization Hermiticity on k=1 P*Q!
        B_herm_test = torch.zeros((1, 4, 4), dtype=torch.complex128)
        B_herm_test[0, 0, 2] = 1j
        B_herm_test[0, 2, 0] = 1j  # Purely imaginary B_QP from odd P_ext = -i E Q
        w_h = torch.tensor([1.0], dtype=torch.complex128)
        pi_ito = (-0.5j) * amp.topt_trace_k1(w_h, B_herm_test, ito_shift=0.5)
        self.assertLess(abs(float(pi_ito.imag.item())), 1e-15)
        self.assertAlmostEqual(float(pi_ito.real.item()), -0.5, places=12)

        # H_6 Ito factor-of-i proof on real linear polarizations ++++ (fast 3x6x4 grid)
        jet6 = amp.BatchedADMJet(6)
        Q_lin = [amp.tt_basis_batch(torch.tensor(p[1:], dtype=torch.complex128).unsqueeze(0))[0, 0] for p in self.p4_bench]
        P_lin = [-1j * complex(p[0]) * Q for p, Q in zip(self.p4_bench, Q_lin)]
        k_lin = [torch.tensor(p[1:], dtype=torch.complex128) for p in self.p4_bench]
        zg3, wz3 = np.polynomial.legendre.leggauss(3)
        ph6 = (np.arange(6) + 0.5) * (2.0 * math.pi / 6)
        Z3, PH3 = np.meshgrid(zg3, ph6, indexing="ij")
        W3 = np.broadcast_to(wz3[:, None] * (2.0 * math.pi / 6), Z3.shape).reshape(-1)
        ST3 = np.sqrt(np.maximum(0.0, 1.0 - Z3 * Z3))
        n3 = np.stack([(ST3 * np.cos(PH3)).reshape(-1), (ST3 * np.sin(PH3)).reshape(-1), Z3.reshape(-1)], axis=-1)
        xr3, wr3 = np.polynomial.legendre.leggauss(4)
        r3 = 2.0 * (xr3 + 1.0); dr3 = 2.0 * wr3
        w3d_i = (dr3[None, :] * (r3[None, :] ** 2) * W3[:, None] / ((2.0 * math.pi) ** 3)).reshape(-1)
        l3 = (r3[None, :, None] * n3[:, None, :]).reshape(-1, 3)
        B = l3.shape[0]
        q0_i = torch.tensor(l3, dtype=torch.complex128)
        w0_i = torch.sqrt((q0_i * q0_i).sum(dim=-1) + 0.05**2)
        B0_i = amp.tt_basis_batch(q0_i)
        Z_B = torch.zeros((B, 3, 3), dtype=torch.complex128)
        Q_e = [Q_lin[r].unsqueeze(0).expand(B, 3, 3) for r in range(4)]
        P_e = [P_lin[r].unsqueeze(0).expand(B, 3, 3) for r in range(4)]
        k_e = [k_lin[r].unsqueeze(0).expand(B, 3) for r in range(4)]
        ks6 = k_e + [q0_i, -q0_i]
        weyl_v = torch.zeros(B, dtype=torch.complex128)
        qp_sum = torch.zeros(B, dtype=torch.complex128)
        with torch.no_grad():
            for pol in (0, 1):
                Bp = B0_i[:, pol]
                rQQ = jet6.eval_H_n_batch(Q_e + [Bp, Bp], P_e + [Z_B, Z_B], ks6)["total"]
                rPP = jet6.eval_H_n_batch(Q_e + [Z_B, Z_B], P_e + [Bp, Bp], ks6)["total"]
                rQP = jet6.eval_H_n_batch(Q_e + [Bp, Z_B], P_e + [Z_B, Bp], ks6)["total"]
                rPQ = jet6.eval_H_n_batch(Q_e + [Z_B, Bp], P_e + [Bp, Z_B], ks6)["total"]
                weyl_v = weyl_v + (-0.25j / w0_i) * rQQ + (-0.25j * w0_i) * rPP
                qp_sum = qp_sum + (rQP + rPQ)
        wt_i = torch.tensor(w3d_i, dtype=torch.complex128)
        int_weyl = complex((wt_i * weyl_v).sum().item())
        int_ito_true = complex((wt_i * (0.25 * qp_sum)).sum().item())
        int_ito_bug = complex((wt_i * (-0.25j * qp_sum)).sum().item())
        # On real linear polarizations ++++, BOTH Weyl and true Ito must be purely imaginary (Hermitian!),
        # whereas W6's -0.25j*(rQP+rPQ) is purely REAL (violating Hermiticity by 90 deg!)
        self.assertLess(abs(int_weyl.real), 1e-12)
        self.assertLess(abs(int_ito_true.real), 1e-12)
        self.assertGreater(abs(int_ito_true.imag), 1e-2)
        self.assertLess(abs(int_ito_bug.imag), 1e-12)
        self.assertGreater(abs(int_ito_bug.real), 1e-2)
        # Integrated Ito/Weyl ratio at Lambda=4 must be < 2% (not 10.7%!)
        self.assertLess(abs(int_ito_true) / abs(int_weyl), 0.02)

    def test_09_measure_jacobian_absorption_and_json_spot_checks(self) -> None:
        """Audit 4g/5b: Verify Paper II Eq. 418 det(M)^{-1/2} absorption to < 1e-13 and
        CPU spot re-evaluations vs saved GPU results_oneloop.json."""
        w0_osc, a2, a4, g4 = 1.3, 0.7, -0.4, 0.9
        c2 = 0.5 * a2 + 0.5 * g4 / (w0_osc**2)
        c4 = a4 / 24.0 + 0.25 * a2 * g4 / (w0_osc**2)
        exact_V1_d4 = 12.0 * w0_osc * (0.5 * c4 - 0.125 * c2 * c2)
        naive_V1_d4 = 12.0 * w0_osc * (-0.125 * (0.5 * g4 / (w0_osc**2)) ** 2)
        blocks_m = {frozenset((i, j)): ((complex(g4), 0j), (0j, complex(a2))) for i in range(4) for j in range(i + 1, 4)}
        blocks_m[frozenset((0, 1, 2, 3))] = ((0j, 0j), (0j, complex(a4)))
        psl_V1_d4 = psl.integrate_vertex([w0_osc], (0.0, 0.0, 0.0, 0.0), blocks_m, quadrature_order=64)
        self.assertLess(abs(psl_V1_d4 - exact_V1_d4) / abs(exact_V1_d4), 1e-13)
        self.assertGreater(abs(naive_V1_d4 - exact_V1_d4) / abs(exact_V1_d4), 0.03)

        # Saved JSON consistency & spot re-evaluations
        a5 = rt.audit_05_json_consistency_and_spot_rechecks(self.w6_json)
        self.assertTrue(a5["h5_zero_dual_gram_leakage_in_json"])
        self.assertLess(a5["h56_parts_max_rel_err"], 1e-13)
        for sname, pc in a5["parts_consistency"].items():
            self.assertLess(pc["max_top_sum_rel_err"], 1e-13, msg=sname)
            self.assertLess(pc["max_pv_plus_cut_rel_err"], 1e-13, msg=sname)
        sp_c = a5["cpu_vs_gpu_spot_rechecks"]
        self.assertLess(sp_c["tree_mmpp_adm_rel_err"], 1e-13)
        self.assertLess(sp_c["tree_pppp_adm_abs"], 1e-13)
        self.assertLess(sp_c["lattice_kmax4_mmpp_rel_diff"], 1e-13)
        self.assertLess(sp_c["lattice_kmax4_pppp_rel_diff"], 1e-13)
        self.assertLess(sp_c["pointwise_bose_swap12_rel_diff"], 1e-13)
        self.assertLess(sp_c["pointwise_bose_swap34_rel_diff"], 1e-13)
        self.assertGreater(sp_c["dual_gram_tad6_spot_leak_L4"], 0.005)
        self.assertLess(sp_c["dual_gram_h5_bub53_spot_leak_L4"], 1e-13)

    def test_10_saved_redteam_results_complete_and_consistent(self) -> None:
        """Verify results_redteam_oneloop.json exists, ran locally (0 Modal), has all
        5 audit pillars + 15 collinear-vs-uniform IR scan points, and zero NaN/Inf anywhere."""
        res_path = OUT_DIR / "results_redteam_oneloop.json"
        self.assertTrue(res_path.exists(), msg="Run redteam_oneloop.py first to generate results_redteam_oneloop.json")

        def _reject_nonfinite(tok: str):
            raise ValueError(f"Non-finite JSON constant in saved artifact: {tok}")

        res = json.loads(res_path.read_text(), parse_constant=_reject_nonfinite)

        def _check_finite_tree(obj: object, path: str = "root") -> None:
            if isinstance(obj, bool):
                return
            if isinstance(obj, (int, float)):
                self.assertTrue(math.isfinite(obj), f"Non-finite number at {path}: {obj}")
            elif isinstance(obj, dict):
                for k, v in obj.items():
                    _check_finite_tree(v, f"{path}.{k}")
            elif isinstance(obj, list):
                for idx, v in enumerate(obj):
                    _check_finite_tree(v, f"{path}[{idx}]")

        _check_finite_tree(res)
        self.assertEqual(res["metadata"]["device"], "cpu")
        self.assertFalse(res["metadata"]["modal_launched"])
        for sec in (
            "audit_01_pv_4d_scope",
            "audit_02_combinatorics_and_signs",
            "audit_03_weinberg_real_part_ir_dissection",
            "audit_04_edge_cases_bugs_and_measure",
            "audit_05_json_consistency_and_spot_rechecks",
        ):
            self.assertIn(sec, res)
        scan = res["audit_03_weinberg_real_part_ir_dissection"]["collinear_vs_uniform_adm_scan"]
        for k in ("boosted_R3p5_collinear", "boosted_R3p5_uniform24x48", "cm_R3p5_collinear"):
            self.assertIn(k, scan)
            self.assertEqual(len(scan[k]["rows"]), 5)
            for row in scan[k]["rows"]:
                self.assertTrue(math.isfinite(row["total_Re"]))
        # Verify CM frame exhibits huge positive +C/m_ir Coulomb pinch blow-up (+0.366 across m=0.10->0.015)!
        cm_rows = scan["cm_R3p5_collinear"]["rows"]
        self.assertGreater(cm_rows[-1]["total_Re"] - cm_rows[0]["total_Re"], 0.30)
        self.assertGreater(scan["cm_R3p5_collinear"]["fit_coulomb_1_over_m_coeff"], 0.005)


if __name__ == "__main__":
    unittest.main(verbosity=2)
