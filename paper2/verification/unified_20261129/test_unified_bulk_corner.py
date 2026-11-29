#!/usr/bin/env python3
"""Comprehensive unittest suite for WAVE2-TRACKC-UNIFIED (unified_bulk_corner_lab.py).

Verifies:
  1. Exact symbolic derivation of the tree-level M2 corner-elimination kernel
     Delta L_eff(omega) = -(gamma_J/2) * [omega^2 / (omega^2 - Omega_c^2)] * |O_bulk|^2
     and the exact 3D Brown-York monopole shell Fourier transform W_tot(q R_*) = 3 sin(q R_*)/(q R_*)^3.
  2. Part 1A Red-Team of B2A-M2: naive fixed-O(1) penalty falsification (dispersion, 5-helicity KLT,
     Lorentz-frame breaking, corner resonance pole), extensive multi-cell repair (beta=0 exact O(1/A_*)
     vs beta=1 O(1/sqrt(A_*))), real-time bulk-corner entanglement & G_q unitarity, and linearized H_2^L
     vs full nonlinear Brown-York H_L^{full} junction coupling.
  3. Part 1B Red-Team of B2B-N2 & Hybrid Cartan/Embadon x M2 U_q(sl_2) (G_q > 0): observer clock
     backreaction (wall clipping + Gaussian energy-width smearing), 3-way Raychaudhuri closure vs
     SO(3) vs area-law comparison, local pixel area commutation with Temperley-Lieb intertwiners.
  4. Part 2(i) Tree-level Einstein KLT preservation as A_*/l_P^2 -> infinity: exact < 1e-13 base
     ADM/BS/KLT match, exact O(l_P^2/A_*) and O(hbar/A_*) slopes, and exact QM interacting H_2+H_3+H_4
     + crossing-mode convergence.
  5. Part 2(ii) Joint Euclidean-Lorentzian reconstruction (< 1e-12 strict tolerances across Models
     U1, U2 with explicit G_q > 0 metric, and U3 Type II_1 observer clock) + all 6 negative tampers.
  6. Part 2(iii) Exact Imposed-vs-Derived audit table & Paper I/II regulator non-equivalence guard.
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import json
import math
import unittest
from pathlib import Path

import numpy as np
import sympy as sp

LAB_DIR = Path(__file__).resolve().parent
if str(LAB_DIR) not in sys.path:
    sys.path.insert(0, str(LAB_DIR))

import unified_bulk_corner_lab as lab  # noqa: E402


TOL = 1e-12


class TestUnifiedBulkCorner(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.results_path = LAB_DIR / "results_trackc_unified.json"
        cls.res = lab.run_all(write_json=False)

    def test_01_symbolic_tree_corner_elimination_and_shell_fourier(self) -> None:
        """Independently prove via SymPy:
          (a) Integrating out delta a_S from L = (1/(2 g_eta)) (da_dot)^2 - (g_J/2)(O - da/R)^2
              gives exact Delta L_eff(omega) = -(g_J/2) * (omega^2 / (omega^2 - Omega_c^2)) * O^2.
          (b) Exact 3D spherical-shell Brown-York kernel w(r) = 1_{r<=R} + (R/r) 1_{r>R} has
              normalized Fourier transform W_tot(x) = 3 sin(x) / x^3.
        """
        w, gJ, gE, R, O = sp.symbols("omega gamma_J gamma_eta R O", positive=True, real=True)
        Omega_c_sq = gJ * gE / R ** 2
        K_a = (w ** 2) / gE - gJ / R ** 2
        J_src = (gJ / R) * O
        # L_eff = -(1/2) J^2 / K_a - (gJ/2) O^2 (stationary point of (1/2) K_a da^2 + J da - (gJ/2) O^2)
        L_eff = sp.simplify(-sp.Rational(1, 2) * J_src ** 2 / K_a - sp.Rational(1, 2) * gJ * O ** 2)
        L_expected = -sp.Rational(1, 2) * gJ * (w ** 2 / (w ** 2 - Omega_c_sq)) * O ** 2
        self.assertEqual(sp.simplify(L_eff - L_expected), 0)
        # Check exact static (omega = 0) cancellation and low-frequency inertia limit:
        self.assertEqual(L_eff.subs(w, 0), 0)
        low_freq_coeff = sp.simplify(sp.series(L_eff, w, 0, 3).removeO().coeff(w, 2))
        self.assertEqual(sp.simplify(low_freq_coeff - (R ** 2 / (2 * gE)) * O ** 2), 0)

        # (b) Verify W_in(x) + W_ext(x) == 3 sin(x) / x^3 via exact symbolic integration
        u, x = sp.symbols("u x", positive=True, real=True)
        # Interior ball: 3 int_0^1 u^2 (sin(x u)/(x u)) du
        w_in = sp.simplify(3 * sp.integrate(u * sp.sin(x * u) / x, (u, 0, 1)))
        self.assertEqual(sp.simplify(w_in - 3 * (sp.sin(x) - x * sp.cos(x)) / x ** 3), 0)
        # Exterior damped limit eps -> 0+: 3 int_1^inf (1/u) u^2 (sin(x u)/(x u)) e^{-eps u} du = 3 cos(x)/x^2
        eps = sp.Symbol("eps", positive=True)
        w_ext = sp.limit(3 * sp.integrate(sp.sin(x * u) * sp.exp(-eps * u) / x, (u, 1, sp.oo)), eps, 0, dir="+")
        self.assertEqual(sp.simplify(w_in + w_ext - 3 * sp.sin(x) / x ** 3), 0)

    def test_02_part1a_m2_naive_falsified_and_extensive_repaired(self) -> None:
        p1a = self.res["part1a_redteam_m2"]
        # Base continuum 5-helicity ADM vs Paper II BS vs KLT match
        for row in p1a["continuum_5helicity_base_check"]:
            self.assertLess(row["adm_vs_klt_err"], 1e-13)
            self.assertLess(row["bs_vs_klt_err"], 1e-10)

        # Naive fixed O(1) (gamma_J=4, gamma_eta=4) FALSIFIED: huge KLT & Lorentz breaking & dispersion shift
        by_ch = {r["channel"]: r for r in p1a["naive_M2_5helicity_KLT_distortion"]}
        self.assertGreater(by_ch["--++"]["klt_rel_err_naive_M2"], 0.5)
        self.assertGreater(by_ch["-++-"]["lorentz_frame_break_naive_M2"], 2.0)
        self.assertGreater(by_ch["++++"]["klt_rel_err_naive_M2"], 1e-3)
        self.assertGreater(by_ch["-+++"]["klt_rel_err_naive_M2"], 5e-2)
        # Resonance pole spike at R = 1.01 R_pole
        pole_peak = max(r["pppp_violation_over_klt"] for r in p1a["corner_resonance_pole_scan"])
        self.assertGreater(pole_peak, 0.15)
        # Naive dispersion stays O(0.17) even at R_* = 16
        self.assertGreater(abs(p1a["dispersion_naive_fixed_O1_sweep"][-1]["anharmonic_2grav_shift"]), 0.1)

        # Extensive multi-cell repair (beta=0): exact O(1/A_*) slope = -1.000, zero ladder wall clipping
        self.assertAlmostEqual(p1a["dispersion_beta0_anharmonic_slope_vs_A"], -1.0, places=3)
        self.assertLess(abs(p1a["dispersion_beta1_anharmonic_slope_vs_A"] + 0.5), 0.03)
        for row in p1a["dispersion_extensive_cell_sweep_beta0"]:
            self.assertLess(row["wall_tail_prob"], 1e-10)

    def test_03_part1a_entanglement_unitarity_and_nonlinear_j0(self) -> None:
        p1a = self.res["part1a_redteam_m2"]
        # Full G_q-metric evolution strictly unitary (< 1e-12), naive metric fails (> 0.5)
        self.assertLess(p1a["entanglement_naive_O1"]["full_G_unitarity_err"], TOL)
        self.assertGreater(p1a["naive_metric_without_Gq_unitarity_err"], 0.5)
        # Bulk purity loss decays monotonically under extensive scaling
        losses = [r["bulk_purity_loss"] for r in p1a["entanglement_extensive_scan"]]
        for i in range(len(losses) - 1):
            self.assertLess(losses[i + 1], losses[i])
        self.assertLess(losses[-1], 1e-8)

        # Linearized H_2^L vs full nonlinear Brown-York H_L^{full} in J_0
        audit = p1a["linearized_vs_full_nonlinear_J0_audit"]
        self.assertGreater(audit["using_linearized_H2_in_J0"]["interior_eigenstate_leakage"], 0.2)
        self.assertLess(audit["using_full_nonlinear_BY_in_J0"]["comm_J0_Hbulk_norm"], 1e-14)
        self.assertEqual(audit["using_full_nonlinear_BY_in_J0"]["interior_eigenstate_leakage"], 0.0)

    def test_04_part1b_n2_clock_and_cartan_uq_hybrid(self) -> None:
        p1b = self.res["part1b_redteam_n2_hybrid"]
        # N2 observer clock backreaction: clips at small q_bar, smears at small sigma_q, recovers at large sigma_q
        scan = p1b["n2_observer_clock_backreaction_scan"]
        self.assertGreater(scan[0]["distortion_from_1"], 0.7)
        self.assertGreater(scan[2]["distortion_from_1"], 0.8)
        self.assertLess(abs(scan[2]["dressed_transition_ratio"] - scan[2]["analytic_no_wall_gauss"]), 1e-14)
        self.assertLess(scan[-1]["distortion_from_1"], 2e-3)

        # 3-way closure vs SO(3) trade-off
        for row in p1b["three_way_closure_comparison"]:
            self.assertGreater(row["fuzzy_HermN_raychaudhuri_nonclosure"], 0.5)
            self.assertLess(row["fuzzy_HermN_SO3_defect"], 1e-14)
            self.assertLess(row["cartan_in_HermN_raychaudhuri_residual"], TOL)
            self.assertLess(row["cartan_2D_embadon_raychaudhuri_residual"], TOL)
            self.assertLess(row["cartan_2D_witt_jacobiator"], TOL)
            self.assertGreater(row["cartan_2D_SO3_hausdorff_defect"], 0.1)
            self.assertEqual(row["per_pixel_quantum_virasoro_c_tot"], 4 * row["N_cell"])
        # Hausdorff SO(3) defect shrinks monotonically as N grows
        h_defs = [r["cartan_2D_SO3_hausdorff_defect"] for r in p1b["three_way_closure_comparison"]]
        self.assertTrue(all(h_defs[i + 1] < h_defs[i] for i in range(len(h_defs) - 1)))

        # Entropy scaling: Cartan-in-Herm(N) FAILS area law (p ~ 0.50); 2D Cartan x M2 U_q PASSES (p = 1.000)
        sc = p1b["entropy_scaling_comparison"]
        self.assertLess(abs(sc["cartan_in_HermN_k4_exponent_p"] - 0.5), 0.03)
        self.assertLess(abs(sc["hybrid_2D_cartan_Uq_k4_exponent_p"] - 1.0), 0.005)
        self.assertLess(
            abs(sc["hybrid_2D_cartan_Uq_k4_slope_vs_Ncell"] - sc["hybrid_2D_cartan_Uq_k4_analytic_slope"]),
            1e-12,
        )
        # Local pixel areas commute with TL intertwiners; local J_{z,c} does not; global J_z does
        alg = p1b["hybrid_algebraic_compatibility"]
        self.assertLess(alg["pixel_area_comm_with_TL_err"], TOL)
        self.assertLess(alg["N6_k4_tl_idem_err"], TOL)
        self.assertLess(alg["N6_k4_tl_braid_err"], TOL)
        self.assertGreater(alg["local_pixel_Jz_comm_with_P0_norm"], 0.5)
        self.assertLess(alg["global_total_Jz_comm_with_P0_err"], TOL)
        self.assertGreater(alg["gq_k4_min_eig"], 0.6)
        self.assertLess(alg["p0_k4_gq_sa_err"], TOL)

    def test_05_part2i_einstein_klt_limit_preservation(self) -> None:
        p2i = self.res["part2i_einstein_limit"]
        sl = p2i["fitted_slopes_vs_A"]
        self.assertLess(abs(sl["total_5hel_KLT_slope"] + 1.0), 0.01)
        self.assertLess(abs(sl["inertia_O_lP2_over_A_slope"] + 1.0), 0.01)
        self.assertLess(abs(sl["bch_quantum_O_hbar_over_A_slope"] + 1.0), 0.01)
        self.assertLess(abs(sl["uq_curvature_slope"] + 2.0), 0.02)
        self.assertLess(p2i["area_scaling_sweep_5hel"][-1]["max_5hel_KLT_rel_err"], 1e-7)
        self.assertLess(p2i["area_scaling_sweep_5hel"][-1]["pppp_helicity_leak_err"], 1e-7)

        # Clean hbar separation: BCH quantum term exact linear in hbar, classical inertia hbar-independent
        hb_sum = p2i["hbar_separation_summary"]
        self.assertAlmostEqual(hb_sum["bch_quantum_slope_vs_hbar"], 1.0, places=10)
        self.assertEqual(hb_sum["classical_inertia_hbar_spread"], 0.0)

        # Exact QM interacting bulk (H_2+H_3+H_4 + crossing sigma_S) convergence
        qm = p2i["qm_interacting_bulk_H234_corner_convergence"]
        for row in qm["sweep"]:
            self.assertLess(row["wall_tail_prob"], 1e-9)
        self.assertLess(qm["sweep"][-1]["gap1_rel_err_vs_bulk_H234"], 1e-7)
        self.assertLess(abs(qm["fitted_gap2_tail_slope_vs_A"] + 1.0), 0.05)

    def test_06_part2ii_joint_reconstruction_strict_tolerances(self) -> None:
        p2ii = self.res["part2ii_reconstruction"]
        for label, st in p2ii["model_U1_bulk_H234_cross_M2_TL"].items():
            with self.subTest(model=f"U1_{label}"):
                self.assertLess(st["h_self_adjoint_err"], TOL)
                self.assertLess(st["expm_vs_spectral_err"], TOL)
                self.assertGreater(st["transfer_min_eig"], 0.0)
                self.assertLess(st["transfer_self_adjoint_err"], TOL)
                self.assertLess(st["max_semigroup_err"], TOL)
                self.assertLess(st["os_gram_identity_err"], TOL)
                self.assertGreater(st["os_min_eig"], -TOL)
                self.assertGreater(st["multi_time_os_min_eig"], 0.0)
                self.assertGreater(st["thermal_os_min_eig"], 0.0)
                self.assertLess(st["max_unitarity_err"], TOL)
                self.assertLess(st["max_lorentzian_group_err"], TOL)
                self.assertLess(st["wick_continuation_err"], TOL)
                self.assertGreater(st["K_kin_red_min_eig"], 0.9)
                self.assertGreater(st["H_bulk_min_eig"], 0.5)

        for label, st in p2ii["model_U2_explicit_Gq_metric"].items():
            with self.subTest(model=f"U2_{label}"):
                self.assertGreater(st["metric_G_min_eig"], 0.5)
                self.assertGreater(st["naive_euclid_nonhermiticity"], 0.5)
                self.assertLess(st["h_self_adjoint_err"], TOL)
                self.assertLess(st["expm_vs_spectral_err"], TOL)
                self.assertGreater(st["transfer_min_eig"], 0.0)
                self.assertLess(st["max_semigroup_err"], TOL)
                self.assertLess(st["os_gram_identity_err"], TOL)
                self.assertGreater(st["os_min_eig"], -TOL)
                self.assertGreater(st["thermal_os_min_eig"], 0.0)
                self.assertLess(st["max_unitarity_err"], TOL)
                self.assertLess(st["wick_continuation_err"], TOL)

        u3 = p2ii["model_U3_N2_TypeII1_observer"]
        self.assertEqual(u3["model_scope"], "finite_dim_type_II1_analogue_observer_clock_control")
        self.assertGreater(u3["H_U3_min_eig"], 0.0)
        self.assertLess(u3["tr_Pi_err"], TOL)
        self.assertLess(u3["max_traciality_err"], TOL)
        self.assertLess(u3["max_semigroup_err"], TOL)
        self.assertLess(u3["max_unitarity_err"], TOL)
        self.assertGreater(u3["type_II1_os_rp_min_eig"], 1e-3)

    def test_07_part2ii_all_six_negative_tampers_trigger(self) -> None:
        tp = self.res["part2ii_reconstruction"]["negative_tampers"]
        self.assertGreater(tp["UT1_drop_Gq_metric"]["euclid_unitarity_err"], 1.0)
        self.assertTrue(tp["UT2_remove_confining_completion"]["plunges_negative"])
        self.assertGreater(tp["UT2_remove_confining_completion"]["transfer_blowup_norm"], 1e50)
        self.assertLess(tp["UT3_broken_OS_reflection"]["broken_os_min_eig"], -0.1)
        self.assertGreater(tp["UT4_noncommuting_area_projection"]["semigroup_defect"], 0.1)
        self.assertGreater(tp["UT5_wrong_junction_sign_u2"]["wrong_u2_rel_err"], 0.49)
        self.assertGreater(tp["UT6_nonherm_and_corrupted_modular_weight"]["nonherm_unitarity_err"], 0.5)
        self.assertGreater(tp["UT6_nonherm_and_corrupted_modular_weight"]["corrupted_modular_beta_traciality_err"], 0.1)

    def test_08_live_uq_metric_and_audit_table_integrity(self) -> None:
        """Live smoke test of Wenzl-Kirillov G_q and audit table completeness."""
        for k in (2, 3, 4):
            uq = lab.build_uq_half_cell_metric_and_projector(k)
            self.assertGreater(uq["gq_min_eig"], 0.45)
            self.assertLess(uq["p0_gq_sa_err"], TOL)
            self.assertLess(uq["singlet_err"], TOL)
            # Exact analytic naive-metric negative eigenvalue check: (1 - sec(pi/(k+2))) / 2
            expected_neg = 0.5 * (1.0 - 1.0 / math.cos(math.pi / (k + 2)))
            self.assertAlmostEqual(uq["naive_re_p0_min_eig"], expected_neg, places=12)

        audit = self.res["part2iii_imposed_vs_derived_audit"]
        classes = {row["classification"] for row in audit}
        self.assertIn("DERIVED_FROM_ACTION", classes)
        self.assertIn("POSTULATED_UV_INPUT", classes)
        self.assertIn("POSTULATED_REGULARIZATION", classes)
        self.assertIn("STRICTLY_DISTINCT_NOT_EQUATED", classes)

        v = self.res["verdicts"]
        self.assertEqual(v["RedTeam_B2A_M2_naive_fixed_O1_penalties"], "FALSIFIED_IN_BULK_SCATTERING_LIMIT")
        self.assertEqual(v["RedTeam_Cartan_in_HermN_subalgebra"], "FALSIFIED_SUB_AREA_EXPONENT_0p5")
        self.assertEqual(v["TrackC_Unified_Part2i_Einstein_KLT_Limit"], "PASS")
        self.assertEqual(v["TrackC_Unified_Part2ii_Joint_Reconstruction"], "PASS")
        self.assertEqual(v["TrackC_Overall_Compatibility_Verdict"], "CONDITIONAL_PASS_STRICTLY_SCALED_UNIFIED_MODEL")

    def test_09_live_interacting_bulk_Gq_transfer_and_tamper(self) -> None:
        """Live execution test of build_unified_interacting_bulk_ops + G_q transfer reconstruction."""
        hbar = 0.25
        bulk = lab.build_unified_interacting_bulk_ops(n_f=2, hbar=hbar, r_star=1.0)
        self.assertGreater(bulk["K_kin_red_min_eig"], 0.9)
        self.assertGreater(bulk["H_bulk_min_eig"], 0.5)
        uq = lab.build_uq_half_cell_metric_and_projector(4)
        i_b = np.eye(bulk["H_bulk_ext"].shape[0], dtype=np.complex128)
        i_q = np.eye(4, dtype=np.complex128)
        g_tot = np.kron(i_b, uq["G_q"])
        q_pen = i_q - uq["P0_alg"]
        h_live = np.kron(bulk["H_bulk_ext"], i_q) + 1.0 * np.kron(i_b, q_pen) + 0.1 * np.kron(bulk["W_R_ext"], q_pen)
        st = lab.verify_transfer_and_unitarity(
            h_live,
            hbar=hbar,
            observables=[np.kron(bulk["QL"], i_q), np.kron(i_b, uq["P0_alg"])],
            metric=g_tot,
        )
        self.assertLess(st["h_self_adjoint_err"], TOL)
        self.assertLess(st["max_semigroup_err"], TOL)
        self.assertLess(st["max_unitarity_err"], TOL)
        self.assertLess(st["wick_continuation_err"], TOL)
        self.assertGreater(st["os_min_eig"], -TOL)
        # Confirm dropping G_q breaks Euclidean Hermiticity on the live coupled operator
        self.assertGreater(lab.op_norm(h_live - h_live.conj().T), 0.3)

    def test_10_saved_json_exists_finite_and_matches_verdicts(self) -> None:
        self.assertTrue(self.results_path.is_file(), "results_trackc_unified.json must exist")

        def _reject_nonfinite(tok: str) -> None:
            raise ValueError(f"Non-finite JSON constant: {tok}")

        with open(self.results_path, "r", encoding="utf-8") as fh:
            saved = json.load(fh, parse_constant=_reject_nonfinite)

        def _check_finite(obj: object) -> None:
            if isinstance(obj, float):
                self.assertTrue(math.isfinite(obj))
            elif isinstance(obj, dict):
                for val in obj.values():
                    _check_finite(val)
            elif isinstance(obj, list):
                for val in obj:
                    _check_finite(val)

        _check_finite(saved)
        self.assertEqual(saved["verdicts"], self.res["verdicts"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
