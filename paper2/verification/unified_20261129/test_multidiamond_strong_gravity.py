#!/usr/bin/env python3
"""Comprehensive unittest suite for Wave 2.5 (Requirements 3 & 5):
Interacting Multi-Diamond Gluing & Strong-Gravity Cavity Horizon / Collapse Consistency.

Runs strictly on local CPU (NEVER launches Modal GPU jobs).
Usage:
  /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 -B -m unittest -v test_multidiamond_strong_gravity.py
"""

from __future__ import annotations

import sys

sys.dont_write_bytecode = True

import json
import math
import unittest
from pathlib import Path

import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import multidiamond_strong_gravity_lab as lab  # noqa: E402

RESULTS_JSON = THIS_DIR / "results_multidiamond.json"


class TestWave25MultiDiamondAndStrongGravity(unittest.TestCase):
    """Behavioral, numerical, and adversarial-tamper tests for Part A & Part B."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.prod = lab.run_all(smoke=False, write_json=False)

    # -------------------------------------------------------------------------
    # Part A Tests: Multi-Diamond Gluing, Associativity, Subdivision & Tampers
    # -------------------------------------------------------------------------

    def test_01_uq_6j_pentagon_and_wk_gq_bracketing(self) -> None:
        """Exhaustive U_q(sl_2) 6j unitarity, Pentagon Identity, Wenzl-Kirillov G_q invariance,
        and 4-strand Y-vertex F-recoupling + negative phase-tamper check."""
        a1 = lab.run_part_a1_pentagon_and_gq_associativity()
        for k_key, entry in a1["pentagon_and_unitarity_by_level"].items():
            self.assertGreater(entry["n_F_matrices_checked"], 20, msg=k_key)
            self.assertGreater(entry["n_pentagon_eqs_checked"], 100, msg=k_key)
            self.assertLess(entry["max_F_unitarity_err"], 1e-13, msg=k_key)
            self.assertLess(entry["max_pentagon_err"], 1e-13, msg=k_key)

        for k_key, wk in a1["wk_gq_3strand_bracketing"].items():
            self.assertLess(wk["coassociativity_err"], 1e-14, msg=k_key)
            self.assertLess(wk["tl3_algebra_err"], 1e-14, msg=k_key)
            self.assertLess(wk["F_alg_unitarity_err"], 1e-13, msg=k_key)
            self.assertLess(wk["F_alg_vs_exact_6j_err"], 1e-13, msg=k_key)
            self.assertLess(wk["Gq_metric_bracketing_invariance_err"], 1e-13, msg=k_key)
            self.assertGreater(wk["Gq_min_eig"], 0.2, msg=k_key)
            self.assertLess(wk["TL_Gq_self_adjoint_err"], 1e-13, msg=k_key)
            self.assertLess(wk["H_TL_tree_equivalence_err"], 1e-13, msg=k_key)

        for k_key, yv in a1["y_vertex_4strand_recoupling"].items():
            self.assertLess(yv["F_signed_unitarity_err"], 1e-14, msg=k_key)
            self.assertLess(yv["F_recouple_e1_to_e2_err"], 1e-14, msg=k_key)
            self.assertLess(yv["F_recouple_H_TL_err"], 1e-14, msg=k_key)
            self.assertLess(yv["e1_e3_comm_err"], 1e-15, msg=k_key)

        # Negative tamper: mismatching k=3 and k=4 in a Pentagon identity breaks it by > 0.05!
        # Test concrete pentagon (j1=j2=j3=j4=1/2, j=0, a=0, y=1/2, c=0, b=1/2) at k=4 vs mixed k=3/4:
        k_good = 4
        rhs_good = lab.uq_F_entry(0, 1, 1, 0, 1, 0, k_good) * lab.uq_F_entry(1, 1, 0, 0, 0, 1, k_good)
        lhs_good = sum(
            lab.uq_F_entry(1, 1, 1, 1, 0, x, k_good)
            * lab.uq_F_entry(1, x, 1, 0, 1, 1, k_good)
            * lab.uq_F_entry(1, 1, 1, 1, x, 0, k_good)
            for x in (0, 2)
        )
        self.assertLess(abs(lhs_good - rhs_good), 1e-14)
        # Tamper: flip sign of F(1,1,1,1,0,2) -> breaks pentagon immediately!
        lhs_bad = (
            lab.uq_F_entry(1, 1, 1, 1, 0, 0, k_good)
            * lab.uq_F_entry(1, 0, 1, 0, 1, 1, k_good)
            * lab.uq_F_entry(1, 1, 1, 1, 0, 0, k_good)
            - lab.uq_F_entry(1, 1, 1, 1, 0, 2, k_good)
            * lab.uq_F_entry(1, 2, 1, 0, 1, 1, k_good)
            * lab.uq_F_entry(1, 1, 1, 1, 2, 0, k_good)
        )
        self.assertGreater(abs(lhs_bad - rhs_good), 0.5)

    def test_02_three_diamond_exact_and_coarse_grained_associativity(self) -> None:
        """Interacting 3-diamond chain exact compatible-budget associativity (< 1e-14 H rel)
        and coarse-grained sequential associativity decay vs A_*/l_P^2."""
        a2 = self.prod["part_a2_3diamond_associativity"]
        self.assertGreaterEqual(len(a2["exact_compatible_budget_associativity"]), 6)
        self.assertLess(a2["max_exact_hamiltonian_rel_diff"], 1e-14)
        self.assertLess(a2["max_exact_spectrum_rel_diff"], 1e-14)
        self.assertLess(a2["max_exact_partition_Z_rel_err"], 1e-11)
        self.assertLess(a2["max_exact_lorentzian_full_err_over_tH"], 1e-13)

        # Verify interacting g_bulk > 0 cases have non-trivial boundary-to-boundary propagation amp!
        nonzero_amps = [
            c["boundary_to_boundary_amp_abs"]
            for c in a2["exact_compatible_budget_associativity"]
            if c["g_bulk"] > 0.0
        ]
        self.assertTrue(all(a > 1e-6 for a in nonzero_amps))

        # Coarse-grained extensive sweep shrinks cleanly with A_*/l_P^2 and beats fixed-O(1) by > 10^4x at R=16
        ext_sw = a2["coarse_grained_extensive_sweep"]
        fix_sw = a2["coarse_grained_fixed_O1_sweep"]
        self.assertLess(a2["cg_extensive_T_slope_vs_A"], -1.0)
        self.assertLess(ext_sw[-1]["T_eff_rel_diff"], 1e-9)
        self.assertGreater(fix_sw[-1]["T_eff_rel_diff"] / ext_sw[-1]["T_eff_rel_diff"], 1e4)

    def test_03_subdivision_1_2_4_os_rp_semigroup_and_yjunction(self) -> None:
        """1 -> 2 -> 4 subdivision OS RP, G_q-self-adjointness, semigroup, graviton amplitude
        convergence, extensive vs fixed-O(1) Y-junction, and s_min sub-Planckian window."""
        a3 = self.prod["part_a3_subdivision_and_yjunction"]
        for key in ("parent_1diamond_reconstruction", "sub2_full_reconstruction_R2", "sub4_full_reconstruction_R2"):
            st = a3[key]
            self.assertLess(st["h_self_adjoint_err"], 1e-12, msg=key)
            self.assertLess(st["max_semigroup_err"], 1e-12, msg=key)
            self.assertGreater(st["os_min_eig"], -1e-12, msg=key)
            self.assertGreater(st["hankel_os_min_eig"], -1e-12, msg=key)
            self.assertGreater(st["gk2_min_eig"], -1e-12, msg=key)
            self.assertGreater(st["thermal_os_min_eig"], -1e-12, msg=key)
            self.assertLess(st["max_unitarity_err"], 1e-12, msg=key)
            self.assertLess(st["wick_continuation_err"], 1e-12, msg=key)

        # Effective Schrieffer-Wolff exterior Hamiltonian preserves exact G_q-SA & semigroup
        for row in a3["subdivision_1_2_4_sweep"]:
            self.assertLess(row["sub2_eff_Gq_sa_err"], 1e-12)
            self.assertLess(row["sub2_eff_semigroup_err"], 1e-12)
            self.assertGreater(row["sub2_os_hankel_min_eig"], -1e-12)
            self.assertGreater(row["sub4_os_hankel_min_eig"], -1e-12)

        # Controllable convergence vs A_*/l_P^2
        sl = a3["fitted_slopes_vs_A"]
        self.assertLess(sl["sub2_graviton_amp_err_slope"], -0.85)
        self.assertLess(sl["sub4_graviton_amp_err_slope"], -0.85)
        self.assertLess(sl["sub2_nonmarkov_semigroup_slope"], -2.0)
        self.assertLess(sl["sub4_nonmarkov_semigroup_slope"], -2.0)
        self.assertAlmostEqual(sl["y_junction_extensive_gap_slope"], -1.0, delta=0.05)

        # Matched boundary-flux Y-junction: extensive decays at O(1/A_*), fixed-O(1) stalls at >25x larger error at R=8 & corner gap drops below bulk gap!
        y_scan = a3["y_junction_extensive_vs_fixed_O1"]
        y_last = y_scan[-1]
        y_r8 = [r for r in y_scan if r["R_star"] == 8.0][0]
        self.assertLess(y_last["extensive_gap_rel_err"], 2e-4)
        self.assertGreater(y_r8["fixed_O1_gap_rel_err"], 0.01)
        self.assertGreater(y_r8["fixed_O1_gap_rel_err"] / y_r8["extensive_gap_rel_err"], 25.0)
        self.assertLess(y_last["fixed_O1_corner_gap"], y_last["bulk_gap_ref"])
        self.assertGreater(y_last["extensive_corner_gap"], 10.0 * y_last["bulk_gap_ref"])

        # Paper I / Track C s_min & rank-cap fusion window
        win = a3["s_min_and_rank_cap_fusion_window"]
        self.assertEqual(win["d0_max_no_empty"], 23)
        self.assertEqual(win["d0_max_with_empty"], 22)
        self.assertAlmostEqual(win["trackc_k4_s_min"], math.log(math.sqrt(3.0)), places=14)
        self.assertLess(win["trackc_k4_rho_min_over_lP"], 0.5)
        by_k = {u["level_k"]: u for u in win["uq_levels"]}
        self.assertFalse(by_k[1]["passes_subplanckian_bound"])
        self.assertFalse(by_k[1]["spin_half_fusion_nontrivial"])
        for k in (2, 3, 4, 5, 6, 10):
            self.assertTrue(by_k[k]["passes_subplanckian_bound"], msg=f"k={k}")
            self.assertTrue(by_k[k]["spin_half_fusion_nontrivial"], msg=f"k={k}")

    def test_04_all_five_adversarial_multidiamond_tampers(self) -> None:
        """Live execution of all 5 adversarial multi-diamond tampers AT1..AT5."""
        a4 = lab.run_part_a4_adversarial_tampers()
        for name, entry in a4.items():
            self.assertTrue(entry["failed_as_expected"], msg=f"Tamper {name} did not fail cleanly: {entry}")

        # Quantitative behavioral checks for each tamper
        self.assertGreater(a4["AT1_drop_hayward_corner"]["gap_rel_err_dropped_hayward"], 0.25)
        self.assertLess(a4["AT1_drop_hayward_corner"]["gap_rel_err_with_hayward"], 5e-3)
        self.assertGreater(a4["AT1_drop_hayward_corner"]["amplification_ratio"], 100.0)

        self.assertGreater(a4["AT2_fixed_O1_penalty"]["distortion_ratio_fixed_over_extensive"], 5.0)
        self.assertLess(a4["AT2_fixed_O1_penalty"]["fixed_O1_corner_gap"], a4["AT2_fixed_O1_penalty"]["bulk_gap_ref"])
        self.assertGreater(a4["AT2_fixed_O1_penalty"]["fixed_O1_monopole_gap_rel_err"], 0.50)
        self.assertGreater(a4["AT2_fixed_O1_penalty"]["monopole_distortion_ratio"], 50.0)

        self.assertLess(a4["AT3_naive_non_Gq_bilinear_metric"]["naive_bilinear_OS_GK2_min_eig"], -0.5)
        self.assertGreater(a4["AT3_naive_non_Gq_bilinear_metric"]["good_Wk_Gq_OS_GK2_min_eig"], 0.1)
        self.assertGreater(a4["AT3_naive_non_Gq_bilinear_metric"]["naive_euclid_unitarity_err"], 0.5)

        self.assertGreater(a4["AT4_mismatched_level_k1_ne_k2"]["mixed_singlet_violation"], 0.1)
        self.assertGreater(a4["AT4_mismatched_level_k1_ne_k2"]["mismatched_F_recoupling_err"], 0.1)
        self.assertGreater(a4["AT4_mismatched_level_k1_ne_k2"]["corner_area_mismatch_rel"], 0.01)

        self.assertGreater(a4["AT5_drop_interior_master_constraint"]["area_energy_tracking_err_dropped_mc"], 0.99)
        self.assertGreater(a4["AT5_drop_interior_master_constraint"]["j0_sq_blowup_factor"], 5.0)

    # -------------------------------------------------------------------------
    # Part B Tests: Strong-Gravity Cavity Horizon, Collapse & Corner Entropy
    # -------------------------------------------------------------------------

    def test_05_cavity_solver_benchmarks_and_pot_tamper(self) -> None:
        """Chebyshev-Legendre solver benchmarks (flat pi^2, Schwarzschild shell, B1 H100 E+/E-)
        plus negative tamper zeroing scalar curvature potential."""
        b1 = self.prod["part_b1_nonlinear_sequences"]
        self.assertLess(b1["grid_info"]["basis_orth_err"], 1e-12)
        bench = b1["benchmarks"]
        self.assertLess(bench["flat_mu1_err"], 1e-12)

        sch = bench["analytic_schwarzschild_shell"]
        self.assertLess(sch["r_AH_rel_err"], 5e-4)
        self.assertLess(sch["A_AH_rel_err"], 5e-5)
        self.assertLess(sch["mot_res"], 1e-8)
        self.assertLess(sch["exterior_lapse_vs_exact_schwarzschild_err"], 5e-4)
        self.assertTrue(sch["exterior_lapse_strictly_positive"])

        for key in ("b1_h100_validation_std", "b1_h100_validation_fine"):
            val = bench[key]
            self.assertLess(val["E+"]["lam_BY_rel_err"], 1e-5, msg=key)
            self.assertLess(val["E+"]["lam_crit_rel_err"], 1e-5, msg=key)
            self.assertLess(val["E-"]["lam_BY_rel_err"], 5e-5, msg=key)
            self.assertLess(val["E-"]["lam_crit_rel_err"], 5e-4, msg=key)

        # Live negative tamper: zeroing Lichnerowicz scalar curvature potential erases E+ Yamabe crossing!
        slv = lab.AxisymCavitySolver(n_rad=12, n_ang=6, Qr=32, Qth=16)
        mu_true = slv.build_background_K(1.65, tweak_pot=1.0)["mu1"]
        mu_tampered = slv.build_background_K(1.65, tweak_pot=0.0)["mu1"]
        self.assertLess(mu_true, 0.2)
        self.assertGreater(mu_tampered, 5.0)

    def test_06_strong_core_quadrupole_ah_and_penrose_bounds(self) -> None:
        """Strong-field axisymmetric quadrupole core sequence: MOTS convergence, quadrupole ellipticity,
        Penrose bound M_irr <= E_BY <= R_*/G, A_AH <= A_*, and strict exterior ADM lapse positivity."""
        seq = self.prod["part_b1_nonlinear_sequences"]["strong_core_quadrupole_sequence"]["steps"]
        ah_steps = [s for s in seq if s["has_AH"]]
        self.assertGreaterEqual(len(ah_steps), 5)
        for s in seq:
            self.assertTrue(s["penrose_M_irr_le_E_BY"])
            self.assertTrue(s["cavity_E_BY_le_1"])
            self.assertTrue(s["cavity_A_AH_le_A_star"])
            self.assertGreater(s["N_global_min"], 0.0)
            self.assertLess(s["newton_res"], 1e-10)
        n_ext_checked = 0
        for s in ah_steps:
            self.assertLess(s["mot_res"], 1e-8)
            self.assertGreater(s["ah_ellipticity"], 0.01)  # Genuine non-spherical quadrupole AH!
            if s["r_AH_avg"] < 0.985:
                self.assertIsNotNone(s["exterior_lapse_outside_AH"], msg="In-range AH row must test exterior lapse")
                n_ext_checked += 1
            if s["exterior_lapse_outside_AH"] is not None:
                self.assertTrue(s["exterior_lapse_outside_AH"]["strictly_positive_outside_AH"])
                self.assertGreater(s["exterior_lapse_outside_AH"]["N_ext_min_interior"], 0.0)
                self.assertLess(s["exterior_lapse_outside_AH"]["N_ext_pde_res"], 1e-8)
        self.assertGreaterEqual(n_ext_checked, 4)
        # Monotonic A_AH growth along increasing mass sequence
        for i in range(len(ah_steps) - 1):
            self.assertGreaterEqual(ah_steps[i + 1]["A_AH"], ah_steps[i]["A_AH"] - 1e-6)

    def test_07_vaidya_quadrupole_collapse_bounce_vs_trapping(self) -> None:
        """Controlled Vaidya-quadrupole collapse: sub-critical bounce vs super-critical AH trapping,
        zero super-Brown-York escape, and linearized-constraint negative tamper."""
        b2 = self.prod["part_b2_vaidya_collapse"]
        sub = b2["subcritical_bounce"]
        self.assertFalse(sub["any_AH_formed"])
        self.assertLess(sub["max_E_BY"], 0.8)
        self.assertGreater(sub["min_lapse"], 0.1)

        sup = b2["supercritical_collapse"]
        self.assertGreaterEqual(sup["n_steps_with_AH"], 3)
        self.assertTrue(sup["all_no_super_BY_escape"])
        self.assertTrue(sup["all_penrose_respected"])
        self.assertTrue(sup["all_A_AH_le_A_star"])
        self.assertTrue(sup["all_exterior_lapse_positive"])
        self.assertTrue(sup["ah_area_monotonic_growth"])
        # Nonlinear E_BY stays <= 1 while linearized E_BY escapes dramatically (> 5)
        self.assertGreater(sup["max_linearized_E_BY_escape"], 5.0)
        self.assertTrue(b2["negative_tamper_linearized_constraint"]["triggered"])

        # Confirm clean transition: early steps have no AH, final step has AH near cavity wall
        self.assertFalse(sup["steps"][0]["has_AH"])
        self.assertTrue(sup["steps"][-1]["has_AH"])
        self.assertGreater(sup["steps"][-1]["A_AH_over_A_star"], 0.95)

    def test_08_corner_entropy_accounting_and_provenance(self) -> None:
        """Corner entropy accounting at fixed A_AH <= A_* vs S_BH = A/(4 G hbar)
        and explicit Derived-vs-Postulated provenance separation."""
        b3 = self.prod["part_b3_corner_entropy"]
        exps = b3["fitted_entropy_exponents_vs_A"]
        self.assertAlmostEqual(exps["Uq_k4_verlinde_exponent"], 1.0, delta=0.01)
        self.assertAlmostEqual(exps["SU2_singlet_catalan_exponent"], 1.0, delta=0.02)
        self.assertAlmostEqual(exps["bulk_only_3D_radiation_exponent"], 0.75, delta=1e-4)

        # At A_*/l_P^2 = 40000, U_q(k=4) Verlinde ratio to S_BH converges tightly to 1.0
        large_full = [
            r
            for r in b3["area_scaling_table"]
            if r["A_star_over_lP2"] == 40000.0 and abs(r["A_over_A_star"] - 1.0) < 1e-12
        ][0]
        self.assertAlmostEqual(large_full["Uq_k4_TrackC_ratio_to_SBH"], 1.0, delta=1e-3)
        # Verify Verlinde subleading shift matches exact O(1) constant ln(2 sin^2(pi/6)/6) = ln(1/12)!
        self.assertAlmostEqual(
            large_full["Uq_k4_TrackC_subleading_shift"],
            large_full["Uq_k4_TrackC_exact_O1_shift"],
            places=8,
        )
        # Verify bulk-only 3D radiation is vastly sub-Bekenstein-Hawking!
        self.assertLess(large_full["bulk_rad_over_SBH"], 0.1)

        # Collapse trajectory respects S(A_AH) <= S_BH(A_*)
        track = b3["collapse_trajectory_entropy_A1e4"]
        self.assertGreaterEqual(len(track), 3)
        self.assertTrue(all(r["respects_cavity_entropy_bound"] for r in track))

        # Provenance tags explicitly distinguish GR derivations from Track C UV pixel postulates
        tags = {entry["tag"] for entry in b3["provenance_derived_vs_postulated"]}
        self.assertIn("DERIVED_FROM_CLASSICAL_GR_CONSTRAINTS", tags)
        self.assertIn("DECLARED_TRACK_C_UV_PIXEL_POSTULATE", tags)

    def test_09_production_artifact_schema_and_all_pass_verdicts(self) -> None:
        """Verify results_multidiamond.json exists, is finite, and passes every verdict gate."""
        self.assertTrue(RESULTS_JSON.exists())

        def _reject_nonfinite(tok: str) -> None:
            raise ValueError(f"Non-finite JSON constant: {tok}")

        with open(RESULTS_JSON, "r", encoding="utf-8") as fh:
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
        verdicts = self.prod["verdicts"]
        self.assertEqual(saved["verdicts"], verdicts)
        expected_pass = [
            "PartA1_Pentagon_and_WK_Gq_Associativity",
            "PartA2_3Diamond_Exact_and_CoarseGrained_Associativity",
            "PartA3_Subdivision_1_2_4_and_YJunction",
            "PartA4_All_5_Adversarial_Tampers_Caught",
            "PartB1_StrongGravity_Nonlinear_Cavity_Sequences",
            "PartB2_Vaidya_Quadrupole_Collapse_and_LinearTamper",
            "PartB3_Corner_Entropy_Accounting_and_Provenance",
        ]
        for k in expected_pass:
            self.assertEqual(verdicts[k], "PASS", msg=f"{k} = {verdicts[k]}")
        self.assertTrue(verdicts["Overall_Requirement_3_Verdict"].startswith("CONDITIONAL_PASS"))
        self.assertTrue(verdicts["Overall_Requirement_5_Verdict"].startswith("CONDITIONAL_PASS"))


if __name__ == "__main__":
    unittest.main()
