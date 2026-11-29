#!/usr/bin/env python3
"""Unit test suite for Track B2A Corner Sewing Lab (corner_sewing_lab.py).

Verifies all four mandatory axes for both Mechanism (M1) and Mechanism (M2):
  1. Area-law entropy scaling ln D(A_*) ~ O(A_*/G*hbar) vs bulk (A_*/G*hbar)^{3/4}
     control, uniform-mode N_cell=1 failure, and U_q(sl_2) k=1 failure.
  2. Two-region gluing closure (C_match = 0, SU(2) and U_q(sl_2) singlets, G_q > 0
     metric, strong k_L + k_R = 0 empty-kernel obstruction vs positive weak master
     constraint, and Temperley-Lieb intertwiner algebra).
  3. Euclidean transfer positivity, exact semigroup law (< 1e-12), Osterwalder-Schrader
     reflection positivity (vacuum, multi-time, thermal), Lorentzian unitarity (< 1e-12),
     Wick-rotation spectral continuation (< 1e-12), classical j=0 and j=2 Dirac bracket
     recovery as hbar -> 0, and explicit M1/M2 boost/spin-ceiling obstructions.
  4. Negative tamper checks (orientation flip, broken reflection, Wick break,
     non-commuting projection semigroup defect, naive U_q inner product non-positivity,
     and wrong junction multiplier sign).
"""

from __future__ import annotations

import json
import math
import sys
import unittest
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
if str(LAB_DIR) not in sys.path:
    sys.path.insert(0, str(LAB_DIR))

import corner_sewing_lab as lab  # noqa: E402


TOL = 1e-12


class TestCornerSewingLab(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.results = lab.run_all()
        results_path = LAB_DIR / "results_b2a_corner_sewing.json"
        cls.saved_results = json.loads(results_path.read_text(encoding="utf-8")) if results_path.exists() else None

    # --- Axis 1: Entropy / State-Count Scaling ---

    def test_bulk_only_radiation_scales_as_three_quarters(self) -> None:
        ctrl = self.results["axis1_scaling"]["controls_bulk_only"]
        self.assertAlmostEqual(ctrl["rad_saddle_power_fit"]["exponent"], 0.75, places=6)
        self.assertAlmostEqual(ctrl["rad_saddle_asymp_power_fit"]["exponent"], 0.75, places=6)
        # Fixed d=2 cavity grows only logarithmically (far below 3/4 and 1)
        d2 = ctrl["fixed_d2_ln_d"]
        self.assertLess(d2[-1], 20.0)
        self.assertLess(ctrl["rad_saddle_ln_d"][-1], self.results["axis1_scaling"]["M1_multicell"]["alpha_1.0"]["ln_d_fixed_area"][-1])

    def test_m1_uniform_fails_and_multicell_achieves_area_law(self) -> None:
        sc = self.results["axis1_scaling"]
        # Uniform N_cell=1 fails area law
        self.assertTrue(all(v == 0.0 for v in sc["M1_uniform_control"]["ln_d_fixed_area"]))
        self.assertLess(sc["M1_uniform_control"]["ln_d_bounded_area"][-1], 10.0)
        # Multi-cell N_cell ~ alpha * N_tot achieves exact O(A_*/G*hbar) scaling
        for key in ("alpha_0.5", "alpha_1.0", "alpha_2.0"):
            entry = sc["M1_multicell"][key]
            exp_asymp = entry["power_fit_vs_A_asymp"]["exponent"]
            self.assertGreater(exp_asymp, 0.98)
            self.assertLess(exp_asymp, 1.02)
            slope_num = entry["linear_fit_vs_N_cell_asymp"]["slope"]
            slope_exact = entry["analytic_slope_vs_N_cell"]
            self.assertLess(abs(slope_num - slope_exact) / slope_exact, 1e-3)
            self.assertGreater(entry["linear_fit_vs_N_cell_asymp"]["r2"], 0.99999)

    def test_m2_su2_and_uq_area_law_and_k1_falsification(self) -> None:
        sc = self.results["axis1_scaling"]
        su2 = sc["M2_SU2"]
        self.assertGreater(su2["power_fit_vs_A_asymp"]["exponent"], 0.98)
        self.assertLess(su2["power_fit_vs_A_asymp"]["exponent"], 1.03)
        self.assertLess(abs(su2["linear_fit_vs_N_cell_asymp"]["slope"] - math.log(2.0)), 2e-3)
        # Subleading log correction matches LQG -3/2 ln(N)
        self.assertAlmostEqual(su2["subleading_log_fit_asymp"]["log_N_coeff"], -1.5, delta=0.02)
        # Variable spin {0, 1/2} ensemble also scales linearly
        vs = su2["variable_spin_0_half"]
        self.assertGreater(vs["power_fit_vs_A_asymp"]["exponent"], 0.98)
        self.assertLess(vs["power_fit_vs_A_asymp"]["exponent"], 1.03)

        # U_q(sl_2) at k=1 is trivial (FALSIFIED for area law)
        uq = sc["M2_Uq_sl2"]
        self.assertEqual(uq["k_1"]["status"], "FALSIFIED_TRIVIAL_K1")
        self.assertTrue(all(abs(v) < TOL for v in uq["k_1"]["ln_d_intertwiner"]))

        # U_q(sl_2) for k >= 2 achieves exact Verlinde linear area law with zero log-N term
        for k in (2, 3, 4, 6, 10):
            uk = uq[f"k_{k}"]
            for nc, chk in uk["bratteli_vs_verlinde"].items():
                self.assertEqual(chk["verlinde"], chk["bratteli"], f"Mismatch at k={k}, N={nc}")
            self.assertGreater(uk["power_fit_vs_A_asymp"]["exponent"], 0.99)
            self.assertLess(uk["power_fit_vs_A_asymp"]["exponent"], 1.02)
            self.assertAlmostEqual(
                uk["linear_fit_vs_N_cell_asymp"]["slope"],
                uk["analytic_slope_vs_N_cell"],
                places=6,
            )
            self.assertLess(abs(uk["subleading_log_fit_asymp"]["log_N_coeff"]), 1e-6)

    # --- Axis 2 & 3: M1 Gluing, Transfer Positivity, Unitarity, Obstructions ---

    def test_m1_gluing_and_junction_obstruction(self) -> None:
        m1 = self.results["axis2_3_M1"]
        cm = m1["gluing_C_match"]
        self.assertLess(cm["commutator_err"], TOL)
        self.assertLess(cm["projector_idempotence_err"], TOL)
        self.assertLess(cm["projector_hermiticity_err"], TOL)
        self.assertEqual(cm["projector_rank"], cm["expected_rank"])
        self.assertLess(cm["constraint_on_physical_err"], TOL)
        self.assertAlmostEqual(cm["induced_gram_min_eig"], 1.0, places=12)

        jn = m1["junction_kL_plus_kR"]
        # Strong kernel is empty for generic incommensurate bulk frequencies & non-commuting with H_bulk
        self.assertEqual(jn["strong_kernel_dim"], 0)
        self.assertGreater(jn["strong_kernel_min_abs_eig"], 1e-3)
        self.assertGreater(jn["commutator_J0_Hbulk_norm"], 0.05)
        # Positive kink penalty and exact preservation of relative area differences
        self.assertGreater(jn["kink_penalty_min_eig"], 0.0)
        self.assertLess(jn["rel_area_diff_comm_with_Vunif_err"], TOL)
        self.assertLess(jn["rel_area_diff_comm_with_Hglued_err"], TOL)
        # Robertson uncertainty product shrinks as O(hbar) and approaches saturation ratio ~ 1
        unc = jn["uncertainty_hbar_sweep"]
        self.assertGreater(unc[0]["delta_J0"], unc[-1]["delta_J0"])
        for row in unc:
            self.assertGreaterEqual(row["uncertainty_product"], row["robertson_bound"] - 1e-14)
            self.assertLess(row["ratio_to_bound"], 1.01)

    def test_m1_transfer_os_unitarity_and_boost_periodicity_obstruction(self) -> None:
        m1 = self.results["axis2_3_M1"]
        for block_name in ("transfer_and_unitarity", "two_bulk_mode_check"):
            st = m1[block_name]
            self.assertLess(st["h_self_adjoint_err"], TOL)
            self.assertLess(st["expm_vs_spectral_err"], TOL)
            self.assertGreater(st["transfer_min_eig"], 0.0)
            self.assertLessEqual(st["transfer_max_eig"], 1.0 + TOL)
            self.assertLess(st["transfer_self_adjoint_err"], TOL)
            self.assertLess(st["max_semigroup_err"], TOL)
            self.assertLess(st["os_gram_identity_err"], TOL)
            self.assertLess(st["os_herm_err"], TOL)
            self.assertGreater(st["os_min_eig"], -TOL)
            self.assertGreater(st["multi_time_os_min_eig"], -TOL)
            self.assertGreater(st["thermal_os_min_eig"], -TOL)
            self.assertLess(st["max_unitarity_err"], TOL)
            self.assertLess(st["max_lorentzian_group_err"], TOL)
            self.assertLess(st["wick_continuation_err"], TOL)
        # Ground state has exact 3-fold permutation degeneracy of local area cells
        self.assertEqual(m1["transfer_and_unitarity"]["ground_state_degeneracy"], 3)
        # Explicit Lorentzian boost periodicity obstruction
        bp = m1["boost_periodicity_audit"]
        self.assertLess(bp["lorentzian_boost_2pi_periodicity_diff"], TOL)
        self.assertGreater(bp["wick_continued_boost_nonunitarity"], 100.0)

    # --- Axis 2 & 3: M2 (SU(2) & U_q(sl_2)) Gluing, Transfer Positivity, Unitarity ---

    def test_m2_su2_and_uq_single_cell_gluing_and_gq_metric(self) -> None:
        m2 = self.results["axis2_3_M2"]
        for sp_key in ("spin_0.5", "spin_1.0"):
            sc = m2["su2_single_cell_gluing"][sp_key]
            self.assertLess(sc["first_class_closure_err"], TOL)
            self.assertEqual(sc["singlet_dim"], 1)
            self.assertLess(sc["projector_idem_err"], TOL)
            self.assertLess(sc["projector_herm_err"], TOL)
            self.assertLess(sc["area_match_on_singlet_err"], TOL)
            self.assertAlmostEqual(sc["singlet_entanglement_entropy"], sc["expected_log_2s_plus_1"], places=12)

        for k_key in ("k_2", "k_3", "k_4"):
            uq = m2["uq_single_cell_gluing"][k_key]
            self.assertLess(uq["singlet_djp_err"], TOL)
            self.assertLess(uq["singlet_djm_err"], TOL)
            self.assertLess(uq["singlet_dk_err"], TOL)
            self.assertGreater(uq["gq_min_eig"], 0.4)
            self.assertLess(uq["gq_adjoint_err"], TOL)
            self.assertLess(uq["gq_unitary_K_err"], TOL)
            self.assertLess(uq["p0_idempotence_err"], TOL)
            self.assertLess(uq["p0_intertwiner_err"], TOL)
            self.assertLess(uq["p0_gq_self_adjoint_err"], TOL)
            # Direct G_q-metric transfer and unitarity check on V_{1/2} x V_{1/2}
            gt = m2["uq_single_cell_G_metric_transfer"][k_key]
            self.assertLess(gt["h_self_adjoint_err"], TOL)
            self.assertLess(gt["max_semigroup_err"], TOL)
            self.assertGreater(gt["transfer_min_eig"], 0.0)
            self.assertGreater(gt["os_min_eig"], -TOL)
            self.assertLess(gt["max_unitarity_err"], TOL)
            self.assertLess(gt["wick_continuation_err"], TOL)

    def test_m2_temperley_lieb_and_coupled_cavity_transfer(self) -> None:
        m2 = self.results["axis2_3_M2"]
        expected_n6 = {"SU2": 5, "Uq_k2": 4, "Uq_k3": 5, "Uq_k4": 5}
        for label, exp_d6 in expected_n6.items():
            tl = m2["intertwiner_temperley_lieb"][label]
            self.assertEqual(tl["N4_dim"], 2)
            self.assertEqual(tl["N6_dim"], exp_d6)
            self.assertLess(tl["N4_tl_idem_err"], TOL)
            self.assertLess(tl["N4_tl_herm_err"], TOL)
            self.assertLess(tl["N4_tl_braid_err"], TOL)
            self.assertLess(tl["N6_tl_idem_err"], TOL)
            self.assertLess(tl["N6_tl_braid_err"], TOL)

        for label in ("SU2", "Uq_k4", "Uq_k3"):
            cm = m2["coupled_glued_cavities"][label]
            self.assertEqual(cm["strong_j0_kernel_dim"], 0)
            self.assertGreater(cm["holonomy_penalty_min_eig"], 0.0)
            st = cm["transfer_and_unitarity"]
            self.assertLess(st["h_self_adjoint_err"], TOL)
            self.assertLess(st["expm_vs_spectral_err"], TOL)
            self.assertGreater(st["transfer_min_eig"], 0.0)
            self.assertLessEqual(st["transfer_max_eig"], 1.0 + TOL)
            self.assertLess(st["max_semigroup_err"], TOL)
            self.assertLess(st["os_gram_identity_err"], TOL)
            self.assertGreater(st["os_min_eig"], -TOL)
            self.assertGreater(st["multi_time_os_min_eig"], -TOL)
            self.assertGreater(st["thermal_os_min_eig"], -TOL)
            self.assertLess(st["max_unitarity_err"], TOL)
            self.assertLess(st["max_lorentzian_group_err"], TOL)
            self.assertLess(st["wick_continuation_err"], TOL)

    # --- Axis 3: Classical hbar -> 0 Recovery of j=0 and j=2 Glued Brackets ---

    def test_classical_j0_bulk_area_drift_and_corner_brackets(self) -> None:
        cl = self.results["axis3_classical_limit"]
        for row in cl["j0_bulk_and_drift_sweep"]:
            self.assertLess(row["qL_pL_err"], TOL)
            self.assertLess(row["qR_pR_err"], TOL)
            self.assertLess(row["qL_dot_err"], TOL)
            self.assertLess(row["pL_dot_err"], TOL)
            self.assertLess(row["qR_dot_err"], TOL)
            self.assertLess(row["pR_dot_err"], TOL)
            self.assertLess(row["area_drift_err"], TOL)
            self.assertLess(row["vacuum_exterior_drift_err"], TOL)
            self.assertGreater(abs(row["area_drift_quantum"]), 0.5)

        # Monotone O(hbar) convergence of {a_S, eta} -> +1 for M1, M2-SU(2), M2-Uq(flat k)
        for key in ("M1_corner_bracket_sweep", "M2_SU2_corner_bracket_sweep", "M2_Uq_flat_k_bracket_sweep"):
            sw = cl[key]
            for i in range(len(sw) - 1):
                self.assertGreater(sw[i]["err_from_1"], sw[i + 1]["err_from_1"])
            self.assertLess(sw[-1]["err_from_1"], 0.005)

        # Finite s_0/k = 0.1 de Sitter scaling converges to exact cos(pi * s_0 / (k+2))
        ds_sw = cl["M2_Uq_ds_fixed_ratio_bracket_sweep"]
        for i in range(len(ds_sw) - 1):
            self.assertGreater(ds_sw[i]["err_from_cos_factor"], ds_sw[i + 1]["err_from_cos_factor"])
        self.assertLess(ds_sw[-1]["err_from_cos_factor"], 0.003)

        # Fixed k=4 single-cell maximum area collapses linearly to 0 as hbar -> 0
        fix_sw = cl["M2_Uq_fixed_k4_obstruction_sweep"]
        self.assertLess(fix_sw[-1]["shortfall_ratio"], 0.02)

    def test_classical_j2_quadrupole_crossing_and_interior_gram(self) -> None:
        j2 = self.results["axis3_classical_limit"]["j2_quadrupole_crossing"]
        self.assertAlmostEqual(j2["omega_lift_exact"], math.sqrt(21.0 / 2.0), places=14)
        self.assertLess(j2["dirac_bracket_sigS_piS_err"], TOL)
        self.assertLess(j2["sigS_dot_err"], TOL)
        self.assertLess(j2["piS_dot_err"], TOL)
        self.assertAlmostEqual(j2["unreduced_zeta_commutator"], 10.0, places=6)
        # Penalty symplectic convergence monotonically approaches sqrt(21/2)
        pc = j2["penalty_symplectic_convergence"]
        for i in range(len(pc) - 1):
            self.assertGreater(pc[i]["rel_err"], pc[i + 1]["rel_err"])
        self.assertLess(pc[-1]["rel_err"], 5e-5)
        self.assertLess(j2["fock_vs_symplectic_lam15_err"], 1e-4)
        # Coupled interior Dirichlet mode preserves exact canonical Dirac brackets and positivity
        im = j2["coupled_interior_dirichlet_mode"]
        self.assertGreater(im["M_L_min_eig"], 0.05)
        self.assertGreater(im["zeta1_zeta2_bracket"], 10.0)
        self.assertAlmostEqual(im["dirac_sigS_piS"], 1.0, places=12)
        self.assertAlmostEqual(im["dirac_qint_pint"], 1.0, places=12)
        self.assertLess(abs(im["dirac_sigS_pint"]), TOL)
        self.assertLess(abs(im["dirac_qint_piS"]), TOL)
        self.assertGreater(im["reduced_kinetic_min_eig"], 0.5)

    # --- Axis 4: Negative Tamper Checks ---

    def test_all_negative_tamper_checks_trigger_measurable_failure(self) -> None:
        tp = self.results["axis4_tampers"]

        # T1-M1: orientation flip
        t1_m1 = tp["T1_M1_orientation_flip"]
        self.assertEqual(t1_m1["aL_plus_aR_positive_kernel_dim"], 0)
        self.assertGreater(t1_m1["aL_plus_aR_min_eig"], 0.1)
        self.assertLess(t1_m1["misoriented_H_EL_minus_ER_min_eig"], -1.0)
        self.assertGreater(t1_m1["misoriented_transfer_norm"], 10.0)

        # T1-M2: SU(2) orientation flip J_L - J_R
        t1_m2 = tp["T1_M2_orientation_flip"]
        self.assertGreater(t1_m2["JL_minus_JR_closure_err"], 0.01)
        self.assertEqual(t1_m2["JL_minus_JR_kernel_dim"], 0)
        self.assertGreater(t1_m2["JL_minus_JR_sq_min_eig"], 0.01)

        # T2: broken OS reflection & non-Hermitian Wick tamper for both M1 and M2
        for mech in ("M1", "M2"):
            t2 = tp["T2_broken_reflection_and_wick"][mech]
            self.assertLess(t2["broken_os_min_eig"], -0.05)
            self.assertGreater(t2["nonherm_transfer_asym"], 0.05)
            self.assertGreater(t2["nonherm_unitarity_err"], 0.1)

        # T3: non-commuting projection semigroup defect
        t3 = tp["T3_noncommuting_projection_semigroup_break"]
        self.assertGreater(t3["commutator_P_K_norm"], 0.5)
        self.assertGreater(t3["semigroup_defect"], 0.05)

        # T4: U_q(sl_2) naive inner product breaks Hermiticity, positivity, and unitarity
        for k_key in ("k_2", "k_3", "k_4"):
            t4 = tp["T4_Uq_naive_metric_tamper"][k_key]
            self.assertGreater(t4["naive_p0_nonhermiticity"], 0.5)
            self.assertLess(t4["naive_re_p0_min_eig"], -0.05)
            self.assertAlmostEqual(t4["naive_re_p0_min_eig"], t4["analytic_re_p0_min_eig"], places=12)
            self.assertGreater(t4["naive_transfer_nonhermiticity"], 0.1)
            self.assertGreater(t4["naive_unitarity_err"], 1.0)

        # T5: wrong junction multiplier sign u_2 = +1/R_*
        t5 = tp["T5_wrong_junction_multiplier_sign"]
        self.assertLess(abs(t5["qR_dot_correct"] - t5["expected_pR"]), 1e-10)
        self.assertGreater(t5["wrong_u2_rel_err"], 0.4)

    def test_saved_results_json_exists_and_matches_verdicts(self) -> None:
        self.assertIsNotNone(self.saved_results, "results_b2a_corner_sewing.json must exist")
        assert self.saved_results is not None
        saved_v = self.saved_results["verdicts"]
        fresh_v = self.results["verdicts"]
        self.assertEqual(set(saved_v.keys()), set(fresh_v.keys()))
        self.assertEqual(fresh_v["M1_periodic_euclidean_boost"]["axis2_weak_master_constraint_gluing"], "PASS_ONE_CELL_CONTROL")
        for key in ("M1_periodic_euclidean_boost", "M2_SU2_and_Uq_sl2_edge_spins"):
            self.assertEqual(saved_v[key], fresh_v[key])
        for num_k, fresh_val in fresh_v["summary_key_numbers"].items():
            self.assertAlmostEqual(saved_v["summary_key_numbers"][num_k], fresh_val, places=12)


if __name__ == "__main__":
    unittest.main(verbosity=2)
