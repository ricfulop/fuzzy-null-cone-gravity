#!/usr/bin/env python3
"""Unit test suite for TRACK-B2B-NULL-DIAMOND (`null_diamond_lab.py`).

Tests every quantitative claim, algebraic identity, non-cancellation check,
scaling law, reflection-positivity theorem, and negative tamper test across
Sections (i)-(v) for BOTH (N1) and (N2) with strict tolerances (no relaxation).
"""

from __future__ import annotations

import json
import math
import os
import tempfile
import unittest

import numpy as np

import null_diamond_lab as lab


class TestNullDiamondLab(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.NamedTemporaryFile(suffix=".json", delete=False)
        cls._tmp.close()
        cls.addClassCleanup(lambda p=cls._tmp.name: os.path.exists(p) and os.remove(p))
        cls.results = lab.run_all(output_json_path=cls._tmp.name)

    # -------------------------------------------------------------------------
    # (i) Derived 4D bulk + null-boundary + joint action & symplectic form
    # -------------------------------------------------------------------------
    def test_01_4d_nonlinear_action_and_symplectic_identities(self):
        s1 = self.results["section_1_action_and_symplectic"]
        self.assertTrue(s1["pass"])
        self.assertEqual(s1["n_nonlinear_4d_trials"], 15)
        self.assertLess(s1["max_raychaudhuri_Rvv_err"], 1e-14)
        self.assertLess(s1["max_null_symplectic_identity_err"], 1e-14)
        self.assertLess(s1["max_cfp_eq626_err"], 1e-14)
        self.assertLess(s1["max_paper2_bondi_sachs_bulk_identity_err"], 1e-13)
        self.assertEqual(s1["symbolic_EL_F_minus_Raychaudhuri"], "0")
        self.assertEqual(s1["symbolic_half_density_Raychaudhuri_residual"], "0")
        self.assertEqual(s1["symbolic_null_joint_corner_residual"], "0")
        # Zero-shear regularity check (hp = hx = 0 must remain finite with exact 0/0 limit)
        zero_fields = [lab.Jet2(1.0), lab.Jet2(0.0), lab.Jet2(1.0), lab.Jet2(0.0), lab.Jet2(0.0), lab.Jet2(0.0, np.ones(4)), lab.Jet2(0.0, -np.ones(4))]
        gz, dgz, d2gz = lab.build_null_metric_jets(zero_fields)
        self.assertTrue(np.all(np.isfinite(gz)) and np.all(np.isfinite(dgz)) and np.all(np.isfinite(d2gz)))

    # -------------------------------------------------------------------------
    # (ii) Raychaudhuri constraint compatibility with finite N
    # -------------------------------------------------------------------------
    def test_02_raychaudhuri_picone_and_near_tip_evasion(self):
        pe = self.results["section_2_raychaudhuri_finite_N"]["picone_and_evasion"]
        self.assertLess(pe["ode_vs_exact_cos_err"], 1e-10)
        self.assertLess(pe["subcritical_picone_lhs"], pe["picone_bound"])
        self.assertGreater(pe["subcritical_rho_min"], 0.0)
        self.assertGreater(pe["supercritical_picone_lhs"], pe["picone_bound"])
        self.assertLess(pe["supercritical_rho_min"], 0.0)
        self.assertTrue(pe["unweighted_energy_evades_no_caustic"])
        scan = pe["near_tip_evasion_scan"]
        self.assertEqual(len(scan), 4)
        for row in scan:
            self.assertTrue(row["caustic_free"])
            self.assertTrue(row["satisfies_picone"])
            self.assertGreater(row["rho_min"], 0.4)
        # Verify unweighted energy grows monotonically by >30x as eps_tip shrinks 0.1 -> 0.003
        self.assertGreater(scan[-1]["unweighted_shear_energy"] / scan[0]["unweighted_shear_energy"], 30.0)

    def test_03_naive_projected_raychaudhuri_nonclosure(self):
        pr = self.results["section_2_raychaudhuri_finite_N"]["naive_projected_raychaudhuri_nonclosure"]
        for key in ("Lmax_2", "Lmax_3"):
            self.assertFalse(pr[key]["closes"])
            self.assertEqual(pr[key]["continuum_jacobiator"], "0")
            self.assertGreater(pr[key]["float_L2_norm"], 0.1)

    def test_04_fuzzy_matrix_raychaudhuri_nonclosure_vs_abelian_subalgebras(self):
        scan = self.results["section_2_raychaudhuri_finite_N"]["fuzzy_matrix_raychaudhuri_nonclosure"]
        self.assertEqual([r["N"] for r in scan], [4, 6, 8, 12])
        smooth_vals = []
        for row in scan:
            # Uniform j=0 and Cartan (CFL2 embadon) subalgebras MUST close to machine precision
            self.assertLess(row["uniform_j0_residual"], 1e-13)
            self.assertLess(row["cartan_embadon_residual"], 1e-13)
            # Non-Abelian fuzzy-S^2_N matrix supertranslations MUST fail to close and match exact trace formula
            self.assertGreater(row["nonabelian_j1_residual"], 1.0)
            self.assertGreater(row["nonabelian_j2_residual"], 1.0)
            self.assertLess(row["nonabelian_j1_formula_err"], 1e-13)
            self.assertLess(row["nonabelian_j2_formula_err"], 1e-13)
            self.assertGreater(row["smooth_low_j_sphere_avg_residual"], 1e-3)
            smooth_vals.append(row["smooth_low_j_sphere_avg_residual"])
        # Smooth low-j sphere-averaged residual must decay monotonically as O(1/N^2)
        for i in range(len(smooth_vals) - 1):
            self.assertLess(smooth_vals[i + 1], smooth_vals[i])
        slope = -np.polyfit(np.log([4, 6, 8, 12]), np.log(smooth_vals), 1)[0]
        self.assertGreater(slope, 1.8)
        self.assertLess(slope, 2.2)

    def test_05_paper1_spin2_bundle_convergence_and_associator(self):
        p1 = self.results["section_2_raychaudhuri_finite_N"]["paper1_spin2_bundle_convergence"]
        self.assertGreater(p1["fitted_slope_sym"], 1.9)
        self.assertLess(p1["fitted_slope_sym"], 2.2)
        self.assertGreater(p1["fitted_slope_onesided"], 0.9)
        self.assertLess(p1["fitted_slope_onesided"], 1.2)
        for row in p1["scan"]:
            self.assertLess(row["casimir_j2_rel_err"], 1e-13)
            # Non-vanishing commutator between scalar F and rectangular shear contraction S_N^{(2)}
            self.assertGreater(row["shear_scalar_commutator_norm"], 1e-2)

    def test_06_quantum_raychaudhuri_anomaly_and_squeezed_negativity(self):
        qa = self.results["section_2_raychaudhuri_finite_N"]["quantum_raychaudhuri_anomaly"]
        self.assertAlmostEqual(qa["c_single_chiral_boson_from_L2"], 1.0, places=12)
        self.assertAlmostEqual(qa["c_single_chiral_boson_from_L3"], 1.0, places=12)
        self.assertAlmostEqual(qa["squeezed_state_norm"], 1.0, places=12)
        self.assertLess(qa["squeezed_analytic_err"], 1e-10)
        self.assertTrue(qa["violates_classical_positivity"])
        self.assertLess(qa["squeezed_min_normal_ordered_sigma2_num"], -0.5)

    def test_07_n2_uniform_j0_constraint_compatibility(self):
        n2c = self.results["section_2_raychaudhuri_finite_N"]["n2_uniform_j0_compatibility"]
        self.assertLess(n2c["max_su2_commutator_err"], 1e-14)
        self.assertEqual(n2c["abelian_self_commutator"], 0.0)

    # -------------------------------------------------------------------------
    # (iii) Exact ln D(A_*) scaling & Type II_1 crossed-product algebra
    # -------------------------------------------------------------------------
    def test_08_entropy_scaling_exponents_and_dp_vs_saddle(self):
        s3 = self.results["section_3_entropy_scaling"]
        ex = s3["asymptotic_exponents_vs_A_over_Gh"]
        # Grassmannian ~ sqrt(A), Paper II BY cavity = A^{3/4}, full-flag / tapered-chiral / N2-KMS ~ A^1
        self.assertGreater(ex["N1_orbit_grassmannian_p"], 0.48)
        self.assertLess(ex["N1_orbit_grassmannian_p"], 0.58)
        self.assertAlmostEqual(ex["Paper2_BY_cavity_p"], 0.75, places=6)
        self.assertGreater(ex["N1_orbit_full_flag_m1_p"], 0.98)
        self.assertLess(ex["N1_orbit_full_flag_m1_p"], 1.05)
        self.assertGreater(ex["N1_tapered_chiral_saddle_p"], 0.98)
        self.assertLess(ex["N1_tapered_chiral_saddle_p"], 1.04)
        self.assertGreater(ex["N2_KMS_edge_chiral_p"], 0.98)
        self.assertLess(ex["N2_KMS_edge_chiral_p"], 1.04)
        # Verify exact DP vs Darwin-Fowler saddle point agree to < 0.2% at N=12
        row12 = [r for r in s3["scaling_table"] if r["N"] == 12][0]
        self.assertLess(row12["N1_dp_vs_saddle_rel_err"], 2e-3)
        # Verify unregulated N1 and full N2 Hilbert dimensions are explicitly recorded as infinite
        for r in s3["scaling_table"]:
            self.assertEqual(r["N1_unregulated_lnD"], "inf")
            self.assertEqual(r["N2_hilbert_dim"], "inf")

    def test_09_n2_exact_type_II1_crossed_product_and_clpw_entropy(self):
        cp = self.results["section_3_entropy_scaling"]["n2_exact_crossed_product_checks"]
        self.assertLess(cp["tr_Pi_err"], 1e-14)
        self.assertLess(cp["max_traciality_err"], 1e-13)
        self.assertGreater(cp["min_operator_noncommutativity"], 1.0)
        self.assertAlmostEqual(cp["max_entropy_state_trace"], 1.0, places=12)
        self.assertLess(abs(cp["max_entropy_state_S_II1"]), 1e-12)
        self.assertLess(cp["diag_state_exact_minus_CLPW"], 1e-12)
        self.assertLess(cp["diag_state_S_II1_exact"], 0.0)
        # Coherent state semiclassical convergence as clock width grows
        cscan = cp["coherent_state_clock_width_scan"]
        for row in cscan:
            self.assertTrue(row["strictly_nonpositive"])
        for i in range(len(cscan) - 1):
            self.assertLess(cscan[i + 1]["abs_diff"], cscan[i]["abs_diff"])
        self.assertLess(cscan[-1]["abs_diff"], 1e-3)
        # UV-finiteness of Delta S_II1 across N = 4..32 while C0(N) grows ~85x
        uv = cp["uv_finiteness_vs_N_scan"]
        for row in uv:
            self.assertLess(row["cancellation_err"], 1e-12)
        self.assertGreater(uv[-1]["C0_subtracted_KMS_entropy"] / uv[0]["C0_subtracted_KMS_entropy"], 80.0)
        # Density blocks must align with dress_operator block basis shape for multiply_blocks
        cp_chk = lab.DiscreteCrossedProductII1(level_ints=[0, 1, 2], dq=0.25, beta=1.0, n_tot_cap=10)
        sig_chk = np.diag([0.5, 0.3, 0.2]).astype(complex)
        f_chk = np.array([math.sqrt(0.6), math.sqrt(0.4)], dtype=complex)
        rho_bl, tr_chk, _, _ = cp_chk.state_density_blocks_and_entropy(sig_chk, f_chk)
        self.assertAlmostEqual(tr_chk, 1.0, places=12)
        a_bl = cp_chk.dress_operator(np.eye(3, dtype=complex), lambda q: 1.0)
        for n_tot in (1, 2):
            self.assertEqual(rho_bl[n_tot].shape, a_bl[n_tot].shape)

    # -------------------------------------------------------------------------
    # (iv) Two-diamond gluing, OS reflection positivity, and 6 negative tampers
    # -------------------------------------------------------------------------
    def test_10_n1_two_diamond_gluing_rp_and_tampers(self):
        g1 = self.results["section_4_gluing_and_reflection_positivity"]["N1_gluing_and_RP"]
        for sub in (g1["SU3_full_flag_Vrho_gluing"], g1["SU3_fundamental_Vomega1_gluing"]):
            self.assertEqual(sub["glued_singlet_rank"], 1)
            self.assertLess(sub["max_constraint_on_P"], 1e-14)
            self.assertLess(sub["idempotence_err"], 1e-14)
            self.assertLess(sub["hermiticity_err"], 1e-14)
        self.assertLess(g1["singlet_exact_match_err"], 1e-14)
        self.assertGreater(g1["H_glue_min_eig"], 0.0)
        self.assertLess(g1["semigroup_sewing_err"], 1e-14)
        self.assertLess(g1["three_diamond_associativity_err"], 1e-14)
        self.assertLess(g1["lorentzian_unitarity_err"], 1e-14)
        self.assertLess(g1["analytic_continuation_err"], 1e-14)
        self.assertGreater(g1["os_reflection_positivity_min_eig"], 1e-2)
        # All 3 negative tamper tests MUST fail as expected
        tp = g1["tamper_tests"]
        self.assertTrue(tp["tamper_1_failed_as_expected"])
        self.assertEqual(tp["tamper_1_wrong_orientation_rank"], 0)
        self.assertTrue(tp["tamper_2_failed_as_expected"])
        self.assertGreater(tp["tamper_2_noncommuting_projection_sewing_err"], 1e-3)
        self.assertTrue(tp["tamper_3_failed_as_expected"])
        self.assertLess(tp["tamper_3_indefinite_metric_RP_min_eig"], -1e-2)

    def test_11_n2_two_diamond_gluing_rp_and_tampers(self):
        g2 = self.results["section_4_gluing_and_reflection_positivity"]["N2_gluing_and_RP"]
        self.assertLess(g2["two_diamond_C_LR_on_Psi_max_norm"], 1e-14)
        self.assertGreater(g2["H_N2_min_eig"], 0.0)
        self.assertLess(g2["semigroup_sewing_err"], 1e-14)
        self.assertLess(g2["lorentzian_unitarity_err"], 1e-13)
        self.assertGreater(g2["type_II1_os_reflection_positivity_min_eig"], 1e-4)
        # All 3 negative tamper tests MUST fail as expected
        tp = g2["tamper_tests"]
        self.assertTrue(tp["tamper_1_failed_as_expected"])
        self.assertTrue(tp["tamper_2_failed_as_expected"])
        self.assertEqual(tp["tamper_2_wrong_sign_gluing_rank"], 0)
        self.assertTrue(tp["tamper_3_failed_as_expected"])
        self.assertGreater(tp["tamper_3_corrupted_modular_beta_traciality_err"], 0.1)

    # -------------------------------------------------------------------------
    # (v) Regulator hygiene & JSON serialization
    # -------------------------------------------------------------------------
    def test_12_regulator_distinctions_and_json_integrity(self):
        s5 = self.results["section_5_paper1_paper2_comparison"]
        self.assertTrue(s5["regulator_distinctions_enforced"])
        regs = s5["regulators"]
        for key in (
            "Paper_I_matrix_monopole",
            "Paper_I_nonlinear_Galerkin",
            "Paper_II_Bondi_Sachs_scattering",
            "Paper_II_Dirichlet_BY_cavity",
            "Track_B2B_N1_null_diamond",
            "Track_B2B_N2_observer_crossed_product",
        ):
            self.assertIn(key, regs)
        with open(self._tmp.name, "r", encoding="utf-8") as fh:
            reloaded = json.load(fh)
        self.assertEqual(reloaded["metadata"]["track"], "TRACK-B2B-NULL-DIAMOND")
        self.assertLess(reloaded["metadata"]["elapsed_seconds"], 120.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
