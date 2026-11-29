#!/usr/bin/env python3
"""Pytest & unittest verification suite for Paper II Requirement 2
(Matter Coupling, Dual Ward Identities, Weinberg Equivalence Principle,
Cachazo-Strominger Subleading Soft Factor, Finite-N Moyal vs Route C Gaunt,
and Adversarial Tamper Tests).

Runs 100% locally on CPU; never invokes or imports Modal.
"""

from __future__ import annotations

import json
import os
import sys
import unittest

import numpy as np

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if THIS_DIR not in sys.path:
    sys.path.insert(0, THIS_DIR)

import matter_ep_lab as lab


class TestMatterEquivalencePrinciple(unittest.TestCase):
    """Comprehensive verification tests for Paper II Requirement 2."""

    @classmethod
    def setUpClass(cls):
        cls.comp_lf = lab.CoupledBondiSachsCompiler(F0=0, max_order=5)
        cls.comp_bs = lab.CoupledBondiSachsCompiler(F0=1, max_order=5)
        cls.nl = lab.verify_nonlinear_coupled_bondi_sachs_identity()
        cls.prop1 = lab.run_prop1_schur_checks(cls.comp_lf, cls.comp_bs)
        cls.part2 = lab.run_4pt_and_ward_suite(cls.comp_lf, cls.comp_bs)
        cls.part3 = lab.run_soft_ep_suite(cls.comp_lf)
        cls.part4 = lab.run_finite_n_regulator_suite(cls.comp_lf)
        cls.part5 = lab.run_tamper_suite(cls.comp_lf)

    # --- Test Group 1: Nonlinear Identity & Proposition 1 Schur Reduction ---
    def test_01_nonlinear_coupled_bondi_sachs_identity(self):
        self.assertLess(self.nl["sqrt_minus_g_err"], 1e-14)
        self.assertLess(self.nl["inverse_metric_err"], 1e-14)
        self.assertLess(self.nl["eh_bulk_identity_err"], 1e-13)
        self.assertLess(self.nl["scalar_lagrangian_err"], 1e-14)
        self.assertLess(self.nl["maxwell_lagrangian_err"], 1e-14)

    def test_02_prop1_schur_complement_and_maxwell_gauss_reduction(self):
        self.assertEqual(self.prop1["symbolic_det_Kc"]["F0_0"], "-16*kv**10")
        self.assertEqual(self.prop1["symbolic_det_Kc"]["F0_1"], "-16*kv**10")
        self.assertTrue(self.prop1["symbolic_Mred_exact_zero_residual_F0_0_and_1"])
        self.assertTrue(self.prop1["symbolic_maxwell_4x4_xi0_limit_exact"])
        self.assertLess(self.prop1["max_numeric_Mred_err"], 1e-12)
        self.assertLess(self.prop1["max_schur_propagator_rel_err"], 1e-11)
        self.assertEqual(self.prop1["maxwell_4x4_rank"], 3)
        self.assertLess(self.prop1["maxwell_4x4_U1_null_err"], 1e-14)
        # Verify linear O(xi) convergence of 4x4 axial-gauge Schur complement
        xi_rows = self.prop1["maxwell_axial_xi_scan"]
        self.assertLess(xi_rows[-1]["m_red_err"], 1e-9)

    # --- Test Group 2: Exact Tree-Level 4-Point Amplitudes Across K ---
    def test_03_scalar_4pt_and_scalar_graviton_amplitudes(self):
        ch = self.part2["channel_errors"]
        for name in (
            "phi4_massless",
            "phi4_massive",
            "phiphi_to_hphm_massless",
            "phiphi_to_hphp_massless",
            "phiphi_to_hphm_massive",
            "phiphi_to_hphp_massive",
            "compton_phih_preserve_massless",
            "compton_phih_flip_massless",
            "compton_phih_preserve_massive",
            "compton_phih_flip_massive",
        ):
            for metric, val in ch[name].items():
                self.assertLess(val, 1e-11, f"{name} ({metric}) = {val}")

    def test_04_maxwell_4pt_compton_and_pair_annihilation_amplitudes(self):
        ch = self.part2["channel_errors"]
        for name in (
            "gggg_same_hel_mmpp",
            "gggg_opp_fwd_mpmp",
            "gggg_opp_bwd_mppm",
            "gggg_flip_pppp",
            "gggg_flip_mppp",
            "compton_gh_gph_to_gph",
            "compton_gh_ghm_to_ghm",
            "compton_gh_flip_g",
            "compton_gh_flip_h",
            "compton_gh_flip_both",
            "gg_to_hphm_fwd",
            "gg_to_hphm_bwd",
            "gg_to_hphm_same_g_vanish",
            "gg_to_hphp_vanish",
            "hhhh_mhv_mmpp",
        ):
            for metric, val in ch[name].items():
                self.assertLess(val, 1e-11, f"{name} ({metric}) = {val}")

    def test_05_compton_factorization_and_universal_eikonal_scaling(self):
        self.assertLess(self.part2["compton_factorization_max_err"], 1e-11)
        last = self.part2["forward_eikonal_scan"][-1]
        self.assertAlmostEqual(last["ratio_gh_pp_over_univ"], 1.0, places=11)
        self.assertLess(abs(last["ratio_gh_pm_over_univ"] - 1.0), 1e-5)
        self.assertLess(abs(last["ratio_phih_over_univ"] - 1.0), 1e-5)
        self.assertLess(abs(last["ratio_hh_over_univ"] - 1.0), 1e-5)

    def test_06_dual_diffeomorphism_and_u1_ward_identities(self):
        w = self.part2["dual_ward_identities"]
        self.assertLess(w["cov_diffeo_k_M_munu_phi_h_m0_max"], 1e-12)
        self.assertLess(w["cov_diffeo_k_M_munu_phi_h_massive_max"], 1e-12)
        self.assertLess(w["cov_diffeo_k_M_munu_gamma_h_max"], 1e-12)
        # Nontrivial O(1) contact-vs-exchange cancellation in Lorenz U(1) Ward identity
        self.assertGreater(w["cov_u1_lorenz_diagram_magnitudes"]["contact"], 1.0)
        self.assertGreater(w["cov_u1_lorenz_diagram_magnitudes"]["u_photon"], 1.0)
        self.assertLess(w["cov_u1_lorenz_k_M_mu_gamma_h_rel"], 1e-12)
        # Direct Bondi-Sachs U(1) longitudinal and q_ref gauge-shift checks
        self.assertLess(w["bs_u1_longitudinal_gggg"], 1e-12)
        self.assertLess(w["bs_u1_longitudinal_gghh"], 1e-12)
        self.assertLess(w["bs_u1_qref_gauge_shift_rel"], 1e-12)
        # SO(3) foliation-rotation invariance across 8 frames
        for ch_name, spread in w["so3_foliation_spreads_8frames"].items():
            self.assertLess(spread, 1e-12, f"SO(3) spread {ch_name} = {spread}")

    # --- Test Group 3: Weinberg Soft-Graviton Theorem, EP & Subleading S^(1) ---
    def test_07_five_point_berends_giele_klt_and_root_invariance(self):
        self.assertLess(self.part3["m5_pure_grav_klt_err"], 1e-11)
        self.assertLess(self.part3["m5_root_permutation_spread"], 1e-11)

    def test_08_weinberg_soft_theorem_and_universal_equivalence_principle(self):
        procs = self.part3["weinberg_5pt_processes"]
        self.assertEqual(len(procs), 9)
        for proc_name, per_hel in procs.items():
            for h_key in ("h_+2", "h_-2"):
                self.assertLess(
                    per_hel[h_key]["richardson_rel_err"], 1e-11,
                    f"Weinberg 5pt {proc_name} {h_key} failed",
                )
        ke = self.part3["kappa_eff_universality"]
        self.assertLess(ke["err_phi_m0"], 1e-11)
        self.assertLess(ke["err_phi_massive"], 1e-11)
        self.assertLess(ke["err_gamma_from_phig"], 1e-11)
        self.assertLess(ke["err_gamma_from_gh"], 1e-11)
        self.assertLess(ke["err_phi_m0_from_phih"], 1e-11)
        self.assertLess(ke["err_graviton_from_phih"], 1e-11)
        self.assertLess(ke["err_graviton_from_gh"], 1e-11)
        self.assertEqual(len(ke["fitted_estimates_real"]), 8)
        self.assertLess(ke["max_species_ep_mismatch"], 1e-11)
        gi = self.part3["soft_gauge_invariance_momentum_cons"]
        self.assertLess(gi["universal_residual"], 1e-14)
        self.assertGreater(gi["tamper_kappa_scalar_1p05"], 0.05)
        self.assertGreater(gi["tamper_kappa_maxwell_0p95"], 0.05)

    def test_09_cachazo_strominger_subleading_soft_theorem(self):
        cs = self.part3["cachazo_strominger_subleading"]
        for tag in ("phi4_m0", "phi4_massive"):
            self.assertGreater(cs[tag]["S1_CS_abs"], 1.0)
            self.assertLess(cs[tag]["S1_richardson_rel_err"], 1e-8)
            self.assertLess(cs[tag]["extension_A_vs_B_w0_limit"], 1e-10)
            # Verify linear O(omega_s) convergence after subtracting S^(1)
            scan = cs[tag]["omega_scan"]
            self.assertLess(scan[-1]["rel_err_S1_at_w"], 1e-4)
            self.assertGreater(scan[0]["rel_err_S1_at_w"] / scan[-1]["rel_err_S1_at_w"], 50.0)

    # --- Test Group 4: Finite-N Fuzzy Moyal vs Route C Band-Limited Gaunt ---
    def test_10_fuzzy_moyal_species_ep_helicity_and_ward_breaking(self):
        # Exact S^2_N Wigner-6j species-dependent EP violation under saturated rank cap
        sat = self.part4["fuzzy_wigner6j_saturated_cap_alpha0p10"]
        row_200 = next(r for r in sat if r["N"] == 200)
        self.assertLess(row_200["w2_sym"], 0.0)  # Sign flip deep below Planck scale!
        self.assertGreater(row_200["ep_diff_sym_w0_w2"], 1e-2)
        self.assertGreater(row_200["ep_diff_one_w0_w2"], 1.0)
        # Tangent-patch Moyal: theta=0 exact, theta=0.05 breaks amplitudes, EP, helicity, and BOTH Wards
        m0 = next(r for r in self.part4["tangent_patch_moyal_scan"] if r["theta_patch"] == 0.0)
        m5 = next(r for r in self.part4["tangent_patch_moyal_scan"] if r["theta_patch"] == 0.05)
        self.assertLess(m0["onesided"]["bs_u1_longitudinal_gh_rel"], 1e-13)
        self.assertLess(m0["onesided"]["ward_diffeo_gh_rel"], 1e-13)
        self.assertLess(m0["onesided"]["ward_u1_lorenz_gh_rel"], 1e-13)
        self.assertGreater(m5["onesided"]["err_gammah"], 0.1)
        self.assertGreater(m5["onesided"]["species_ep_ratio_shift_gh_over_ph"], 0.01)
        self.assertGreater(m5["onesided"]["hel_mix_phiphi_hphp"], 1e-3)
        self.assertGreater(m5["onesided"]["bs_u1_longitudinal_gh_rel"], 1e-3)
        self.assertGreater(m5["onesided"]["ward_diffeo_gh_rel"], 1e-3)
        self.assertGreater(m5["onesided"]["ward_u1_lorenz_gh_rel"], 1e-3)

    def test_11_route_c_band_limited_gaunt_exact_subplanck_and_planck_turnon(self):
        # S^2 spin-weighted associativity: <= 1e-12 for j < N/2, sharp O(0.1+) at j = N/2
        self.assertLess(self.part4["route_c_s2_sub_planck_max_defect"], 1e-12)
        at_half = self.part4["route_c_s2_at_planck_j_half_N"]
        self.assertGreater(at_half["scalar_grav_assoc_defect"], 0.2)
        self.assertGreater(at_half["maxwell_grav_assoc_defect"], 0.2)
        self.assertGreater(at_half["pure_grav_assoc_defect"], 0.2)

        # Direct Route C scattering & dual Ward scan across j/N = 0.10..0.80
        for r in self.part4["route_c_scattering_and_ward_scan"]:
            if r["j_ext_over_N"] < 0.5:
                self.assertEqual(r["truncated_channels"], 0)
                self.assertLess(r["err_phi4"], 1e-12)
                self.assertLess(r["err_phih"], 1e-12)
                self.assertLess(r["err_gammah"], 1e-12)
                self.assertLess(r["ward_diffeo_ph_rel"], 1e-12)
                self.assertLess(r["ward_diffeo_gh_rel"], 1e-12)
                self.assertLess(r["ward_u1_lorenz_gh_rel"], 1e-12)
            else:
                self.assertGreater(r["truncated_channels"], 0)
                self.assertGreater(r["err_gammah"], 1.0)
                self.assertGreater(r["ward_diffeo_gh_rel"], 0.5)
                self.assertGreater(r["ward_u1_lorenz_gh_rel"], 0.5)
        # Route C Weinberg EP preserved at j_ext = 0.45 N < N/2
        self.assertLess(self.part4["route_c_weinberg_ep_err_j0p45N"], 1e-11)

    # --- Test Group 5: All 5 Adversarial Tampers Trigger Large Errors ---
    def test_12_adversarial_tamper_a_kappa_scalar_1p05(self):
        ta = self.part5["tamper_a_kappa_scalar_1p05"]
        self.assertTrue(ta["detected"])
        self.assertGreater(ta["phih_amp_rel_err"], 0.5)
        self.assertGreater(ta["cov_diffeo_ward_rel_err"], 1e-2)
        self.assertGreater(ta["bs_so3_foliation_spread"], 0.5)
        self.assertGreater(ta["weinberg_soft_ep_rel_err"], 0.02)

    def test_13_adversarial_tamper_b_kappa_maxwell_0p95(self):
        tb = self.part5["tamper_b_kappa_maxwell_0p95"]
        self.assertTrue(tb["detected"])
        self.assertGreater(tb["gammah_amp_rel_err"], 0.5)
        self.assertGreater(tb["cov_diffeo_ward_rel_err"], 5e-3)
        self.assertGreater(tb["bs_so3_foliation_spread"], 1.0)
        self.assertGreater(tb["weinberg_soft_ep_rel_err"], 0.04)

    def test_14_adversarial_tamper_c_drop_VA_constraint_exchange(self):
        tc = self.part5["tamper_c_drop_VA_constraint_exchange"]
        self.assertTrue(tc["detected"])
        self.assertGreater(tc["phi4_rel_err"], 0.3)
        self.assertGreater(tc["gggg_rel_err"], 1.0)
        self.assertGreater(tc["phih_rel_err"], 1.0)
        self.assertGreater(tc["gammah_rel_err"], 0.8)
        self.assertGreater(tc["gammah_drop_all_grav_constr_rel_err"], 3.0)

    def test_15_adversarial_tamper_d_drop_maxwell_gauss_Au(self):
        td = self.part5["tamper_d_drop_maxwell_gauss_Au"]
        self.assertTrue(td["detected"])
        self.assertGreater(td["gggg_rel_err"], 1.0)
        self.assertGreater(td["gammah_rel_err"], 10.0)
        self.assertGreater(td["u1_qref_shift_rel_err"], 0.3)

    def test_16_adversarial_tamper_e_onesided_moyal_fixed_pperp(self):
        te = self.part5["tamper_e_onesided_moyal_fixed_pperp"]
        self.assertTrue(te["detected"])
        self.assertGreater(te["gammah_amp_rel_err"], 0.2)
        self.assertGreater(te["cov_diffeo_ward_rel_err"], 2e-3)
        self.assertGreater(te["cov_u1_lorenz_ward_rel_err"], 1e-2)
        self.assertGreater(te["s2_N200_j20_w2_err"], 2.0)
        self.assertGreater(te["s2_N200_j20_ep_split_w0_w2"], 1.0)

    def test_17_results_json_artifact_present_and_consistent(self):
        json_path = os.path.join(THIS_DIR, "results_matter_ep.json")
        self.assertTrue(os.path.exists(json_path), "results_matter_ep.json must exist")
        with open(json_path) as fh:
            data = json.load(fh)
        for key in (
            "meta",
            "part1_nonlinear_identity",
            "part1_prop1_schur_reduction",
            "part2_4pt_scattering_and_wards",
            "part3_weinberg_soft_ep_and_subleading",
            "part4_finite_n_moyal_vs_route_c",
            "part5_adversarial_tampers",
        ):
            self.assertIn(key, data)
        saved_p3 = data["part3_weinberg_soft_ep_and_subleading"]["kappa_eff_universality"]
        self.assertLess(saved_p3["max_species_ep_mismatch"], 1e-11)
        self.assertAlmostEqual(
            saved_p3["max_species_ep_mismatch"],
            self.part3["kappa_eff_universality"]["max_species_ep_mismatch"],
            delta=1e-12,
        )
        saved_rc = data["part4_finite_n_moyal_vs_route_c"]
        self.assertAlmostEqual(
            saved_rc["route_c_weinberg_ep_err_j0p45N"],
            self.part4["route_c_weinberg_ep_err_j0p45N"],
            delta=1e-12,
        )
        self.assertEqual(
            [r["truncated_channels"] for r in saved_rc["route_c_scattering_and_ward_scan"]],
            [r["truncated_channels"] for r in self.part4["route_c_scattering_and_ward_scan"]],
        )
        for tkey, tval in self.part5.items():
            self.assertEqual(data["part5_adversarial_tampers"][tkey]["detected"], tval["detected"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
