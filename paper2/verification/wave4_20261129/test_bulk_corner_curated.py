#!/usr/bin/env python3
"""Comprehensive local-CPU verification test suite for Paper II v0.4
Curated Bulk-Corner-Relativity Unification Package (all 7 Red-Team fixes).

Strictly local CPU, zero GPU/Modal calls, zero tolerance relaxations, zero skips.
Tests both live mathematical/physical engines in bulk_corner_curated_lab.py and
every curated measurement in results_bulk_corner_curated.json.
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import json
import math
import unittest
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import linalg

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import bulk_corner_curated_lab as lab


class TestCuratedBulkCornerUnification(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.json_path = HERE / "results_bulk_corner_curated.json"
        if not cls.json_path.exists():
            lab.run_all(write_json=True)
        cls.res = json.loads(cls.json_path.read_text(encoding="utf-8"))
        cls.p1 = cls.res["part1_pure_GR_brown_york_quantization"]
        cls.p2 = cls.res["part2_so3_equivariant_berezin_toeplitz_corner"]
        cls.p3 = cls.res["part3_correspondence_and_tampers"]

    # -------------------------------------------------------------------------
    # 1. Hygiene, Non-Equivalence Guard, Synthetic-Proxy Deletion & Verdicts
    # -------------------------------------------------------------------------
    def test_01_no_gpu_no_synthetic_proxy_and_all_7_verdicts_pass(self) -> None:
        src = (HERE / "bulk_corner_curated_lab.py").read_text(encoding="utf-8")
        src_test = Path(__file__).resolve().read_text(encoding="utf-8")
        forbidden_prefix = "/" + "Users" + "/"
        self.assertNotIn(forbidden_prefix, src)
        self.assertNotIn(forbidden_prefix, src_test)
        self.assertNotIn("scratch-" + "db17dab4", src)
        self.assertNotIn("work" + "trees", src)
        self.assertEqual(lab.OUT_DIR, HERE)
        self.assertTrue((lab.UNIFIED_REF_DIR / "results_b1_gpu.json").is_file())
        self.assertTrue((lab.UNIFIED_REF_DIR / "results_trackc_unified.json").is_file())
        self.assertNotIn("import modal", src)
        self.assertNotIn("import torch", src)
        # Confirm synthetic 4x4 proxy & ill-conditioned periodic Fourier fit are completely gone
        self.assertNotIn("M_base = np.diag([1.0, 2.2, 3.7, 5.1])", src)
        self.assertNotIn('"gluing_associativity_scan"', src)
        self.assertNotIn("gluing_associativity_scan", json.dumps(self.res))
        self.assertNotIn("P_per = 2.5 * L", src)
        self.assertNotIn("2D covariant Dirichlet", src)
        self.assertEqual(self.res["schema"], "wave4_bulk_corner_curated_v04")
        for k, v in self.res["verdicts"].items():
            self.assertTrue(v, f"Curated verdict {k} must be True")
        guard = self.p3["correspondence_ledger"]["non_equivalence_guard"]
        self.assertIn("NEVER equated", guard)
        for token in ("S_FSG", "S_redTT_HMC", "Berezin-Toeplitz", "24h campaign"):
            self.assertIn(token, guard)

    # -------------------------------------------------------------------------
    # 2. Fix 1: Genuine Finite-N Spin-w Monopole Berezin-Toeplitz Matter EP
    # -------------------------------------------------------------------------
    def test_02_fix1_live_and_saved_monopole_bt_matter_ep(self) -> None:
        # Live Bloch-sphere quadrature check at N=10 for w=0,1,2 (symmetric & holomorphic)
        N = 10
        mu, wmu = leggauss(24)
        th1 = np.arccos(mu)
        ph1 = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
        TH, PH = np.meshgrid(th1, ph1, indexing="ij")
        W_sph = (wmu[:, None] * np.full((1, 24), 2.0 * math.pi / 24)).ravel()
        th_f, ph_f = TH.ravel(), PH.ravel()
        Y20 = lab._spin_weighted_Y(2, 0, 0, th_f, ph_f)

        for dims_fn in (lambda w: (N + w, N - w), lambda w: (N + 2 * w, N)):
            for w in (0, 1, 2):
                dL, dR = dims_fn(w)
                Yw = lab._spin_weighted_Y(2, 0, w, th_f, ph_f)
                Tw = lab._spin_bt_operator(dL, dR, Yw, th_f, ph_f, W_sph)
                Bw = lab._spin_bt_symbol(dL, dR, Tw, th_f, ph_f)
                beta_q = float(np.real(np.sum(W_sph * Bw * Yw.conj())))
                beta_ex = lab.exact_spin_bt_beta(dL, dR, 2)
                self.assertLess(abs(beta_q - beta_ex), 1e-12)
                T0_L = lab._spin_bt_operator(dL, dL, Y20, th_f, ph_f, W_sph)
                T0_R = lab._spin_bt_operator(dR, dR, Y20, th_f, ph_f, W_sph)
                kin = float(np.real(np.trace(Tw @ Tw.conj().T)))
                v_cont = float(np.real(np.sum(W_sph * Y20 * Yw * Yw.conj())))
                v_op_j = 0.5 * float(np.real(np.trace(T0_L @ Tw @ Tw.conj().T) + np.trace(Tw @ T0_R @ Tw.conj().T))) / kin
                op_ex = lab.exact_spin_bt_op_ratios(dL, dR, 2, 2, 2)["ratio_op_jordan_bt"]
                self.assertLess(abs(v_op_j / v_cont - op_ex), 1e-12)

        ep = self.p2["matter_equivalence_principle"]
        self.assertLess(ep["max_closed_form_vs_bloch_quadrature_err"], 1e-12)
        sl = ep["asymptotic_slopes_N64_to_256"]
        self.assertAlmostEqual(sl["sym_beta_split_asympt_slope_vs_N"], -1.0, delta=0.04)
        self.assertAlmostEqual(sl["hol_beta_split_asympt_slope_vs_N"], -1.0, delta=0.05)
        self.assertAlmostEqual(sl["sym_op_jordan_bt_asympt_slope_vs_N"], -2.0, delta=0.05)
        self.assertAlmostEqual(sl["hol_op_jordan_bt_asympt_slope_vs_N"], -2.0, delta=0.05)

        sat = ep["saturated_cap_N200_j20"]
        self.assertTrue(sat["symmetric_Npmw"]["op_jordan_bt_wrong_sign_vs_GR_plus1"])
        self.assertTrue(sat["holomorphic_N_Nplus2w"]["op_jordan_bt_wrong_sign_vs_GR_plus1"])
        self.assertAlmostEqual(sat["symmetric_Npmw"]["op_jordan_bt_rel_EP_split_w0_w2"], 0.17123, delta=1e-3)
        self.assertAlmostEqual(sat["holomorphic_N_Nplus2w"]["op_jordan_bt_rel_EP_split_w0_w2"], 0.25866, delta=1e-3)
        rem = ep["hybrid_continuum_remark"]
        self.assertIn("DEMOTED_TO_HYBRID_CONTINUUM_REMARK", rem["status"])
        self.assertAlmostEqual(rem["N200_j20_damping_fraction"], 0.8780, delta=1e-3)

    # -------------------------------------------------------------------------
    # 3. Fix 2: 2D Coupled (E2, B2) Q24x28/D=22 & Non-Quadratic Self-Binding
    # -------------------------------------------------------------------------
    def test_03_fix2_2d_coupled_eb_Q24x28_D22_and_nonquad_self_binding(self) -> None:
        c2 = self.p1["coupled_2mode_EB_quantization"]
        self.assertIn("quadratic-kinetic", c2["kinetic_ordering_label"])
        self.assertIn("flat-measure symmetric", c2["kinetic_ordering_label"])
        self.assertEqual(c2["quadrature"]["Qr_d"], 24)
        self.assertEqual(c2["quadrature"]["Qth_d"], 28)
        conv = c2["convergence_2d"]
        self.assertEqual([r["D_2d"] for r in conv], [12, 16, 18, 20, 22])
        for r in conv:
            self.assertTrue(r["S_spd_even"])
            self.assertTrue(r["S_spd_odd"])
            self.assertGreater(r["S_min_eig_even"], 0.0)
        e0_seq = [r["E0_even"] for r in conv]
        for a, b in zip(e0_seq[:-1], e0_seq[1:]):
            self.assertGreater(a, b)
        self.assertAlmostEqual(c2["converged_D22_quad_E0"], 2.28903, delta=5e-4)
        self.assertAlmostEqual(c2["converged_D22_quad_E1_even"], 4.31792, delta=1e-3)

        nq = c2["nonquadratic_2d_self_binding"]
        self.assertAlmostEqual(nq["c04_EE"], -0.07006, delta=5e-4)
        self.assertAlmostEqual(nq["c04_BB"], -0.05392, delta=5e-4)
        self.assertAlmostEqual(nq["c04_EB"], -0.11863, delta=1e-3)
        self.assertGreater(nq["p10_10_overestimate_factor"], 4.35)
        self.assertLess(nq["resummed_HO_2d_cross"], -0.025)
        self.assertAlmostEqual(nq["calibrated_nonquad_2d_E0"], 2.2117, delta=3e-3)
        os2 = c2["standalone_os_unitarity_even_D22"]
        self.assertLess(os2["max_unitarity_err"], 1e-12)
        self.assertGreaterEqual(os2["os_vacuum_min_eig"], -1e-14)

    # -------------------------------------------------------------------------
    # 4. Fix 3: Genuine U_q(sl_2)_k Multi-Diamond Network with Pure-GR H_BY
    # -------------------------------------------------------------------------
    def test_04_fix3_genuine_uq_multidiamond_network_and_subdivision(self) -> None:
        # Live Wenzl-Kirillov 3-strand G_q > 0 bracketing invariance at k=4
        live_gq3 = lab._verify_uq_3strand_gq_bracketing_invariance(4)
        self.assertLess(live_gq3["Gq_bracketing_invariance_err"], 1e-13)
        self.assertLess(live_gq3["F_alg_vs_exact_6j_err"], 1e-13)
        self.assertGreater(live_gq3["Gq_min_eig"], 0.0)
        self.assertAlmostEqual(live_gq3["Gq_min_eig"], 0.39438174, delta=1e-6)

        md = self.p2["so3_equivariant_corner_and_multidiamond"]["genuine_uq_multidiamond_network"]
        self.assertTrue(md["replaces_synthetic_4x4_proxy"])
        self.assertLess(md["max_exact_3d_hamiltonian_rel_diff"], 1e-13)
        self.assertLess(md["max_exact_3d_transfer_rel_err"], 1e-10)
        self.assertLess(md["max_exact_3d_bdy_amp_diff"], 1e-13)
        self.assertLess(md["sequential_sw_extensive_T_slope_vs_A"], -1.5)
        # Extensive beats fixed-O(1) at R_*=8 in sequential SW associativity
        ext_r8 = md["sequential_sw_3diamond_extensive_sweep"][-1]["T_eff_rel_diff"]
        fix_r8 = md["sequential_sw_3diamond_fixed_O1_sweep"][-1]["T_eff_rel_diff"]
        self.assertLess(ext_r8, 0.05 * fix_r8)

        sub = md["subdivision_1_2_4_pure_GR_Gq"]
        self.assertLess(sub["sub2_graviton_amp_slope_vs_A"], -0.7)
        self.assertLess(sub["sub4_graviton_amp_slope_vs_A"], -0.7)
        self.assertLess(sub["sub2_nonmarkov_slope_vs_A"], -1.5)
        self.assertLess(sub["sub4_nonmarkov_slope_vs_A"], -1.5)
        for key in ("parent_1diamond_reconstruction", "sub2_R2_reconstruction", "sub4_R2_reconstruction"):
            self.assertLess(sub[key]["max_unitarity_err"], 1e-12, key)
            self.assertGreaterEqual(sub[key]["os_vacuum_min_eig"], -1e-13, key)
        for row in sub["sweep_R1_to_R8"]:
            self.assertGreaterEqual(row["sub2_exterior_os_hankel_min_eig"], -1e-13)
            self.assertGreaterEqual(row["sub4_exterior_os_hankel_min_eig"], -1e-13)

    # -------------------------------------------------------------------------
    # 5. Fix 4: Corner End(V_J) Non-Trivial SO(3) Operator & Jones Braids
    # -------------------------------------------------------------------------
    def test_05_fix4_corner_EndVJ_nontrivial_SO3_and_jones_braids(self) -> None:
        # Live verification of fuzzy-sphere Laplacian Delta_FS on End(V_{3/2}): exact spectrum {0, 2^3, 6^5, 12^7}
        Jx, Jy, Jz, _, _ = lab.su2_generators(4)
        I4 = np.eye(4, dtype=np.complex128)
        Delta = sum((np.kron(Ja, I4) - np.kron(I4, Ja.T)) @ (np.kron(Ja, I4) - np.kron(I4, Ja.T)) for Ja in (Jx, Jy, Jz))
        eigs_live = np.sort(np.real(linalg.eigvalsh(0.5 * (Delta + Delta.conj().T))))
        self.assertLess(np.max(np.abs(eigs_live - np.array([0.0] + [2.0] * 3 + [6.0] * 5 + [12.0] * 7))), 1e-13)

        cg = self.p2["so3_equivariant_corner_and_multidiamond"]
        self.assertEqual(cg["N_bt"], 4)
        self.assertEqual(cg["dim_End_VJ"], 16)
        self.assertLess(cg["delta_FS_spectrum_err"], 1e-13)
        self.assertLess(cg["so3_metric_invariance_err"], 1e-13)
        self.assertLess(cg["so3_H_corner_invariance_err"], 1e-13)
        self.assertLess(cg["so3_smeared_area_equivariance_err"], 1e-13)
        self.assertTrue(cg["corner_has_nonzero_gap1"])
        os_c = cg["os_unitarity_Gq"]
        self.assertGreater(os_c["gap1"], 0.5)
        self.assertLess(os_c["H_sa_err"], 1e-13)
        self.assertLess(os_c["max_unitarity_err"], 1e-12)
        self.assertGreaterEqual(os_c["os_vacuum_min_eig"], -1e-13)

        jb = cg["jones_spherical_braid_audit"]
        self.assertLess(jb["loop_val_check_err"], 1e-14)
        self.assertLess(jb["braid_unitarity_max_err"], 1e-13)
        self.assertLess(jb["braid_yang_baxter_err"], 1e-13)
        self.assertAlmostEqual(jb["braid_deviation_from_I_CS"][0], 1.84776, delta=1e-4)
        self.assertGreater(min(jb["braid_commutator_with_H_TL"]), 1.4)
        self.assertGreater(jb["braid_R1_transforms_e2_norm"], 1.4)
        self.assertLess(jb["full_2pi_twist_Delta2_eq_minus_I_err"], 1e-13)
        self.assertLess(cg["uq_k4_pentagon_max_err"], 1e-13)
        self.assertEqual(cg["uq_k4_pentagon_checked"], 121)

    # -------------------------------------------------------------------------
    # 6. Fix 5: Well-Conditioned (cond=1.0) 1D Weyl, Self-Adjoint p_D^2, N=64
    # -------------------------------------------------------------------------
    def test_06_fix5_well_conditioned_1d_weyl_pD2_and_horizon_ceiling(self) -> None:
        # Live exact harmonic oscillator check for composite momentum quadrature
        omega, hb = 8.346656, 0.01
        qw = 12.0 * math.sqrt(hb / omega)
        L = 2.0 * qw
        N = 36
        p_grid, dp_w = lab._momentum_quadrature_composite(N, L, hb)
        ph = lab._phi_hat_sine(p_grid, N, L, hb)
        H_p2 = np.real((ph.conj() * (dp_w * (p_grid ** 2))[None, :]) @ ph.T)
        tq, wq = leggauss(160)
        qi, wi = qw * tq, qw * wq
        phi = math.sqrt(2.0 / L) * np.sin(np.outer(np.arange(1, N + 1) * math.pi / L, qi + qw))
        V_ho = (phi * (0.25 * omega * omega * qi * qi * wi)[None, :]) @ phi.T
        ev = linalg.eigvalsh(0.5 * (H_p2 + H_p2.T) + V_ho)
        self.assertLess(abs(ev[0] / hb - 0.5 * omega), 1e-10)
        self.assertLess(abs(ev[1] / hb - 1.5 * omega), 1e-10)

        for mode in ("E2_m0", "B2_m0"):
            mm = self.p1["single_mode_quantization"][mode]
            self.assertTrue(mm["K_pad_cliff_removed"])
            conv = mm["grid_and_basis_convergence_24_36_48_64"]
            self.assertEqual([r["n_basis"] for r in conv], [24, 36, 48, 64])
            for r in conv:
                self.assertAlmostEqual(r["basis_cond"], 1.0, delta=1e-10)
                self.assertLess(r["max_abs_expansion_coeff"], 5.0)
                self.assertGreater(r["pD2_spectral_bracket"]["psd_K_min_eig"], 0.0)
                self.assertTrue(r["pD2_spectral_bracket"]["weyl_E0_inside_pD2_bracket"])
            self.assertLess(mm["E0_conv_36_to_48_rel"], 1e-4)
            self.assertLess(mm["E0_conv_48_to_64_rel"], 1e-5)
            self.assertLess(mm["orth_sine_vs_orth_cosine_E0_rel_N48"], 1e-5)
            # Weak-field RS 2nd-order PT (< 1% at kap=0.06 with cond=1.0 orth_cosine)
            wf = mm["weak_field_kappa_scan"]
            self.assertAlmostEqual(wf[0]["basis_cond"], 1.0, delta=1e-10)
            self.assertLess(wf[0]["rel_err_Delta_E0_2"], 0.01)
            self.assertLess(wf[0]["rel_err_Delta_E1_2"], 0.01)
            # Strong-field positivity through hbar_eff = 5.0 AND strictly PSD p_D^2 kinetic
            hscan = mm["horizon_ceiling_and_ordering_scan"]
            self.assertEqual(hscan[-1]["hbar_eff"], 5.0)
            for row in hscan:
                self.assertGreater(row["E0_weyl"], 0.0)
                self.assertGreater(row["pD2_psd_K_min_eig"], 0.0)
            self.assertGreater(hscan[0]["n_states_below_E_max"], hscan[-1]["n_states_below_E_max"])
            self.assertLess(hscan[-1]["Z_beta1_tail_rel"], 1e-10)

    # -------------------------------------------------------------------------
    # 7. Fix 6: Table 2.2 1/N & (2*pi)^2 Normalization, N=64, & N=4 Cl_5 Proof
    # -------------------------------------------------------------------------
    def test_07_fix6_table2p2_normalization_N64_and_N4_Cl5(self) -> None:
        h2h = self.p2["head_to_head_N_sweep_4_to_64"]
        self.assertEqual([r["N"] for r in h2h], [4, 6, 8, 12, 16, 24, 32, 48, 64])
        for r in h2h:
            self.assertLess(r["bt_SO3_equivariance_err"], 1e-12)
            self.assertGreaterEqual(r["bt_positive_cap_min_eig"], -1e-15)
        self.assertLess(h2h[-1]["bt_raychaudhuri_rel_4pi2_norm"], 3e-3)
        exp = self.p2["fitted_scaling_exponents_N24_to_64"]
        self.assertAlmostEqual(exp["bt_commutator_vs_N"], -1.0, delta=0.04)
        self.assertAlmostEqual(exp["bt_raychaudhuri_4pi2_vs_N"], -2.0, delta=0.05)
        self.assertAlmostEqual(exp["bt_jordan_witt_jacobi_vs_N"], -2.0, delta=0.05)
        self.assertGreater(exp["raw_all_random_HermN_1_over_N_vs_N"], -1.6)
        self.assertAlmostEqual(exp["area_law_exponent_Uq_k4"], 1.0, delta=0.02)
        self.assertLess(abs(exp["lnD_Uq_k4_slope_per_cell"] - exp["lnD_Uq_k4_exact_analytic"]), 1e-12)

        n4_cl5 = self.p2["n4_witt_jacobi_cl5_explanation"]
        self.assertEqual([r["N"] for r in n4_cl5], [4, 5, 6])
        self.assertLess(abs(n4_cl5[0]["wigner_6j_222_JJJ"]), 1e-14)
        self.assertLess(n4_cl5[0]["anticomm_T1_T2_norm2"], 1e-14)
        self.assertLess(n4_cl5[0]["J_full_rel"], 1e-14)
        for r in n4_cl5:
            self.assertLess(r["identity_J_eq_half_comm_err"], 1e-15)
            self.assertLess(r["J_221_norm2"], 1e-14)
        self.assertGreater(n4_cl5[1]["J_full_rel"], 0.80)

    # -------------------------------------------------------------------------
    # 8. Fix 7: Live U1/U2/U3-GR, All 4 Radii Decoupling & Programmatic Ledger
    # -------------------------------------------------------------------------
    def test_08_fix7_live_U123_GR_all_4_radii_and_programmatic_ledger(self) -> None:
        u = self.p1["unified_pure_GR_corner_models"]
        self.assertIn("quadratic-kinetic", u["scope_disclosure"])
        self.assertIn("phenomenological", u["scope_disclosure"])

        for lbl, st in u["model_U1_GR"].items():
            self.assertAlmostEqual(st["pure_GR_bulk_E0_D22_quad"], 2.28903, delta=5e-4, msg=lbl)
            self.assertLess(st["max_unitarity_err"], 1e-12, lbl)
            self.assertGreaterEqual(st["os_vacuum_min_eig"], -1e-13, lbl)
        for lbl, st in u["model_U2_GR_explicit_Gq"].items():
            self.assertTrue(st["below_horizon_ceiling_16pi"], lbl)
            self.assertLess(st["max_unitarity_err"], 1e-12, lbl)
            raw = st["raw_unsymmetrized_check"]
            self.assertLess(raw["G_sa_direct_err"], 1e-14, lbl)
            self.assertLess(raw["max_imag_eval"], 1e-12, lbl)
            self.assertLess(raw["raw_expm_G_unitarity_err"], 1e-11, lbl)
            self.assertGreaterEqual(raw["raw_expm_os_min_eig"], -1e-13, lbl)

        u3 = u["model_U3_GR_TypeII1"]
        self.assertTrue(u3["uses_live_unrounded_pure_GR_H_BY"])
        self.assertFalse(u3["uses_random_GUE"])
        self.assertLess(u3["tr_Pi_err"], 1e-13)
        self.assertLess(u3["max_traciality_err"], 1e-13)
        self.assertLess(u3["max_semigroup_err"], 1e-13)
        self.assertLess(u3["max_unitarity_err"], 1e-12)
        self.assertLess(u3["direct_thermal_vs_gram_err"], 1e-13)
        self.assertGreater(u3["type_II1_os_rp_min_eig"], 1e-4)

        ext = u["extensive_stiffness_gap_decoupling"]
        self.assertEqual([r["R_star"] for r in ext], [1.0, 2.0, 4.0, 8.0])
        self.assertLess(ext[-1]["gap1_rel_err"], 1e-5)
        self.assertLess(ext[-1]["gap2_rel_err"], 1e-5)

        led = self.p3["correspondence_ledger"]
        self.assertTrue(led["generated_programmatically_from_live_json"])
        led_blob = json.dumps(led)
        self.assertNotIn("4.4e-8", led_blob)
        self.assertNotIn("0.590->0.088", led_blob)
        self.assertNotIn("exact 0.0 EP split", led_blob)
        self.assertIn("3.68e-08", led_blob)
        self.assertIn("0.481->0.075", led_blob)

    # -------------------------------------------------------------------------
    # 9. Fix 7: All 8 Non-Circular Deconfounded Adversarial Tampers (AT1-AT8)
    # -------------------------------------------------------------------------
    def test_09_fix7_all_8_noncircular_deconfounded_tampers(self) -> None:
        t = self.p3["adversarial_tampers"]
        self.assertTrue(t["all_8_tampers_failed_decisively"])
        self.assertTrue(t["all_8_tampers_non_circular"])
        keys = [
            "AT1_remove_Yamabe_wall",
            "AT2_drop_Gq_metric",
            "AT3_fixed_O1_gamma_eta",
            "AT4_raw_onesided_Moyal",
            "AT5_wrong_u2_sign",
            "AT6_non_positive_Berezin_map",
            "AT7_stelle_ghost_and_nonhermitian_OS",
            "AT8_zero_Lichnerowicz_Rbar",
        ]
        for k in keys:
            self.assertTrue(t[k]["failed_decisively"], k)
            self.assertTrue(t[k]["non_circular"], k)

        # AT3 deconfounded (crossing_boundary fixed)
        at3 = t["AT3_fixed_O1_gamma_eta"]
        self.assertEqual(at3["deconfounded_fixed_form_factor"], "crossing_boundary")
        self.assertGreater(at3["R10_degradation_factor"], 1000.0)
        self.assertGreater(at3["R40_degradation_factor"], 400.0)
        self.assertGreater(at3["ir_resonance_pole_degradation_factor"], 10000.0)
        # AT4 with restored 1/N trace normalization
        at4 = t["AT4_raw_onesided_Moyal"]
        self.assertTrue(at4["trace_1_over_N_restored"])
        self.assertGreater(at4["saturated_cap_N200_j20_onesided_EP_split"], 1.6)
        # AT5 tied directly to live pure-GR cavity + exterior junction
        at5 = t["AT5_wrong_u2_sign"]
        self.assertTrue(at5["tied_to_live_pure_GR_cavity_junction"])
        self.assertAlmostEqual(at5["exterior_qdot_rel_err"], 0.50, delta=0.02)
        self.assertAlmostEqual(at5["interior_qdot_rel_err"], 2.00, delta=1e-6)
        self.assertGreater(at5["adm_junction_generator_E0_correct_u2"], 1.5)
        self.assertLess(at5["adm_junction_generator_E0_wrong_u2"], -5.0)
        self.assertGreater(at5["coupled_penalized_E0_rel_shift"], 0.35)
        # AT7 genuine Stelle ghost pole (pointwise C > 0 yet OS Hankel indefinite) + non-Hermitian transfer
        at7 = t["AT7_stelle_ghost_and_nonhermitian_OS"]
        self.assertTrue(at7["no_trivial_gram_negation"])
        self.assertGreater(at7["stelle_correlator_pointwise_min_positive"], 0.0)
        self.assertLess(at7["stelle_os_hankel_min_eig"], -1e-3)
        self.assertGreater(at7["nonhermitian_transfer_asymmetry"], 0.1)
        self.assertGreater(at7["nonhermitian_lorentzian_unitarity_err"], 1.0)

    # -------------------------------------------------------------------------
    # 10. Live Cavity Solver 2x2 Green's Identity & 5-Helicity KLT Check
    # -------------------------------------------------------------------------
    def test_10_live_cavity_2x2_green_and_klt_decoupling(self) -> None:
        solver = lab.AxisymEB2CavitySolver(D_max=16, L_max=10, D_york=10, Qr=34, Qth=24)
        self.assertLess(solver.orth_err, 1e-13)
        self.assertLess(solver.flat_mu1_err, 1e-12)
        bg = solver.background_data(0.6, 0.5)
        yk = solver.solve_york_gram(bg, active_modes=(0, 1))
        self.assertLess(yk["orth_res"], 1e-12)
        ep = 1e-3
        H0 = bg["H_BY"]
        He = solver.solve_qp_from_bg(bg, yk, np.array([ep, 0.0]), tol=1e-13)["H_BY"]
        Hb = solver.solve_qp_from_bg(bg, yk, np.array([0.0, ep]), tol=1e-13)["H_BY"]
        Hpp = solver.solve_qp_from_bg(bg, yk, np.array([ep, ep]), tol=1e-13)["H_BY"]
        Hpm = solver.solve_qp_from_bg(bg, yk, np.array([ep, -ep]), tol=1e-13)["H_BY"]
        M_fd = np.array([[(He - H0) / ep**2, (Hpp - Hpm) / (4 * ep**2)], [(Hpp - Hpm) / (4 * ep**2), (Hb - H0) / ep**2]])
        self.assertLess(linalg.norm(M_fd - yk["M_inv"]) / linalg.norm(yk["M_inv"]), 1e-6)

        p_base = lab._make_boosted_4pt_kinematics()
        m_adm = lab._adm_tree_4pt_m4(p_base, (-2, -2, +2, +2))
        m_klt = lab._klt_m4_mhv(p_base, (0, 1))
        self.assertLess(abs(m_adm - m_klt) / abs(m_klt), 1e-13)
        sh_fix = lab._corner_4pt_shift(p_base, (-2, +2, +2, -2), 4.0, 4.0, 10.0, 0.0, mode_form_factor="crossing_boundary")
        sh_ext = lab._corner_4pt_shift(p_base, (-2, +2, +2, -2), 4.0, 2.0 * 4.0 * math.pi * 100.0, 10.0, 0.0, mode_form_factor="crossing_boundary")
        self.assertGreater(abs(sh_fix["delta_M4_total"]) / abs(sh_ext["delta_M4_total"]), 1000.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
