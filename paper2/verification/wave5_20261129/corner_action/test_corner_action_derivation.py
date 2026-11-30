#!/usr/bin/env python3
"""Local CPU unit test suite for Wave 4 Track W4-2 (corner_action_derivation.py).

Runs 100% on local CPU with ZERO Modal launches, ZERO skipped tests,
ZERO relaxed tolerances, and mandatory negative tamper tests.
"""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import corner_action_derivation as cad  # noqa: E402


class TestCornerActionDerivation(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        # Ensure importing cad never imports modal
        cls.modal_loaded_at_import = "modal" in sys.modules
        cls.sec1 = cad.run_section1_palatini_holst_equivalence(smoke=True)
        cls.sec2 = cad.run_section2_symplectic_dichotomy(smoke=True)
        cls.sec3 = cad.run_section3_entropy_gamma_vs_selfdual(smoke=True)
        cls.sec4 = cad.run_section4_multimode_typeII1_gsl(smoke=True)

    def test_01_zero_modal_launch_on_cpu_suite(self) -> None:
        self.assertFalse(self.modal_loaded_at_import)
        self.assertNotIn("modal", sys.modules)

    def test_02_symbolic_palatini_holst_and_mm(self) -> None:
        sym = self.sec1["symbolic_proofs"]
        self.assertTrue(sym["pass"])
        self.assertEqual(sym["star_sq_plus_I_err"], 0)
        self.assertEqual(sym["det_holst_map_residual"], 0)
        self.assertEqual(sym["self_dual_projector_idem_err"], 0)
        self.assertEqual(sym["self_dual_projector_rank"], 3)
        self.assertEqual(sym["symbolic_4d_holst_torsion_free_residual"], "0")
        self.assertEqual(sym["symbolic_mm_expansion_residual"], 0)
        self.assertEqual(sym["symbolic_time_gauge_theta_bi_residual"], 0)

    def test_03_nonlinear_4d_jets_and_bondi_sachs_tetrad(self) -> None:
        j_err = self.sec1["nonlinear_4d_jet_checks"]["max_errors"]
        for k, val in j_err.items():
            self.assertLess(val, 1e-14, msg=f"Nonlinear jet error {k}={val}")
        bs_err = self.sec1["nonlinear_4d_jet_checks"]["bondi_sachs_null_tetrad_errors"]
        for k, val in bs_err.items():
            self.assertLess(val, 1e-13, msg=f"BS null tetrad error {k}={val}")

    def test_04_weak_field_4th_order_adm_and_5hel_klt(self) -> None:
        wf = self.sec1["weak_field_4th_order_and_klt"]
        self.assertLess(wf["adm_r4_spatial_match_rel_err"], 1e-14)
        self.assertLess(wf["adm_r4_holst_max"], 1e-14)
        self.assertLess(wf["max_holst_4pt_order1_to_4"], 1e-13)
        self.assertLess(wf["max_ph_vs_klt_rel_err"], 1e-12)
        self.assertLess(wf["max_ph_vs_adm_rel_err"], 1e-12)
        self.assertEqual(len(wf["channels"]), 5)
        for ch in wf["channels"]:
            self.assertLess(ch["palatini_holst_vs_klt_rel_err"], 1e-12)
            self.assertLess(ch["max_gamma_sweep_shift"], 1e-13)

    def test_05_scalar_maxwell_bondi_sachs_weinberg_ep(self) -> None:
        ep = self.sec1["matter_bondi_sachs_ep"]
        self.assertLess(ep["nonlinear_2jet_eh_err"], 1e-14)
        self.assertLess(ep["nonlinear_2jet_scalar_err"], 1e-14)
        self.assertLess(ep["nonlinear_2jet_maxwell_err"], 1e-14)
        self.assertLess(ep["weinberg_max_inter_species_ep_mismatch"], 1e-10)
        self.assertEqual(ep["weinberg_global_sign"], 1)
        self.assertLess(ep["holst_matter_distortion"], 1e-13)

    def test_06_negative_tamper_torsion_and_bianchi_break(self) -> None:
        t1a = self.sec1["negative_tampers"]["T1a_nonzero_axial_torsion"]
        self.assertGreater(t1a["jet_holst_nonzero"], 0.05)
        self.assertGreater(t1a["jet_palatini_eh_distortion"], 0.5)
        self.assertGreater(t1a["klt_4pt_holst_rel_shift"], 0.1)

        t1b = self.sec1["negative_tampers"]["T1b_broken_bianchi_and_ep_split"]
        self.assertGreater(t1b["jet_holst_nonzero"], 1e-3)
        self.assertGreater(t1b["klt_4pt_holst_rel_shift"], 0.05)
        self.assertGreater(t1b["matter_ep_tamper_5pt_err"], 0.01)

    def test_07_corner_pullback_and_branch_a_pure_metric_nogo(self) -> None:
        pb = self.sec2["presymplectic_pullback_checks"]
        self.assertLess(pb["palatini_4d_vs_3d_err"], 1e-13)
        self.assertLess(pb["holst_4d_vs_3d_err"], 1e-13)
        self.assertLess(pb["total_theta_vs_bi_err"], 1e-13)
        self.assertLess(pb["holst_3d_stokes_corner_err"], 1e-12)

        ba = self.sec2["branch_a_pure_metric_gamma_inf"]
        self.assertLess(ba["jacobi_check"]["diff_r_sl2_jacobi_err"], 1e-13)
        self.assertEqual(ba["discrete_area_eigenvalues_count"], 0)
        self.assertEqual(ba["nontrivial_finite_unitary_reps_count"], 0)
        self.assertTrue(ba["type_II1_mathematically_forced"])
        for rep in ba["finite_dim_sl2R_obstructions"]:
            self.assertLess(rep["sl2R_algebra_err"], 1e-13)
            self.assertGreater(rep["boost_nonunitarity_err"], 0.4)
            self.assertLess(rep["hermitian_metric_min_eig"], -0.5)
        for tr in ba["naive_truncation_nogo"]:
            self.assertGreater(tr["sl2R_bracket_truncation_defect"], 0.3)
            self.assertGreater(tr["canonical_xp_truncation_defect"], 0.5)

    def test_08_branch_b_isolated_horizon_cs_and_uq_gq(self) -> None:
        bb = self.sec2["branch_b_finite_gamma_isolated_horizon"]
        self.assertLess(bb["direct_bulk_to_cs_stokes_err"], 1e-11)
        for row in bb["uq_quantization_checks"]:
            self.assertEqual(row["verlinde_dim_N6"], row["bratteli_dim_N6"])
            self.assertLess(row["tl_idem_err"], 1e-13)
            self.assertLess(row["tl_braid_err"], 1e-13)
            self.assertLess(row["max_pentagon_err"], 1e-13)
            self.assertGreater(row["gq_min_eig"], 0.4)
            self.assertLess(row["p0_gq_sa_err"], 1e-14)
            # Negative tamper: dropping G_q -> I produces negative eigenvalue in Re(P_0)
            self.assertLess(row["naive_metric_re_p0_min_eig"], -0.05)

    def test_09_real_gamma0_and_q_deformation_scaling(self) -> None:
        for sw in self.sec3["sommerfeld_watson_real_k_checks"]:
            self.assertLess(sw["abs_err"], 1e-12)
        rg = self.sec3["real_gamma_0_and_q_deformation"]
        self.assertAlmostEqual(rg["gamma_DL_Meissner_inf"], 0.2375329579659206, places=13)
        self.assertAlmostEqual(rg["gamma_SU2_GM_inf"], 0.27406685823283, places=13)
        self.assertLess(abs(rg["c2_DL_measured_largest_k"] - rg["c2_DL_analytic"]), 0.02)
        self.assertLess(abs(rg["c2_SU2_measured_largest_k"] - rg["c2_SU2_analytic"]), 0.02)
        self.assertLess(abs(rg["verlinde_microcanonical_k16"][-1]["S_over_SBH"] - 1.0), 0.01)

    def test_10_fgnp_analytic_continuation_gamma_pm_i_and_gaps(self) -> None:
        fg = self.sec3["fgnp_analytic_continuation_gamma_pm_i"]
        rows = fg["area_sweep"]
        first = rows[0]
        last = rows[-1]
        self.assertEqual(first["A_star"], 100.0)
        self.assertTrue(first["N8_below_casimir_floor"])
        self.assertEqual(last["A_star"], 1000000.0)
        self.assertFalse(last["N8_below_casimir_floor"])
        self.assertAlmostEqual(last["N4_large_s_S_over_SBH"], 1.00000880, delta=1e-6)
        self.assertGreater(last["extensive_N_s1_S_over_SBH"], 2.0)
        self.assertLess(abs(last["extensive_N_s1_S_over_SBH"] - 2.2390), 1e-2)
        self.assertAlmostEqual(last["extensive_s05_casimir_gap_ratio"], 1.0 / (2.0 ** 0.5), places=12)
        self.assertGreaterEqual(len(fg["explicit_assumptions_and_discrepancies"]), 4)

    def test_11_multimode_type_II1_uv_finiteness_and_crosscheck(self) -> None:
        self.assertLess(self.sec4["fock_truncation_convergence_M4"][-1]["trunc_rel_err"], 1e-4)
        for cc in self.sec4["full_dense_vs_grouped_exact_crosscheck"]:
            self.assertLess(cc["abs_diff"], 1e-12)
            self.assertLess(cc["trace_err"], 1e-13)
        for tp in self.sec4["traciality_and_trace_Pi"]["tr_Pi_checks"]:
            self.assertLess(tp["tr_Pi_minus_1_err"], 1e-13)
        self.assertLess(self.sec4["traciality_and_trace_Pi"]["M8_traciality_err"], 1e-13)

        uv = self.sec4["uv_divergence_vs_finiteness_Nq256"]
        self.assertGreater(uv["S_bare_growth_M16_over_M4"], 3.5)
        self.assertLess(uv["Delta_S_II1_M12_M16_change"], 5e-3)
        self.assertLess(uv["Delta_S_II1_total_spread"], 1e-3)

    def test_12_generalized_second_law_and_negative_tampers(self) -> None:
        pulses = self.sec4["generalized_second_law_M16"]
        self.assertEqual(len(pulses), 4)
        for p in pulses:
            self.assertTrue(p["gsl_nonnegative"], msg=f"GSL failed for {p['pulse']}")
            self.assertLess(p["gsl_vs_typeII1_err"], 1e-3)
        # Cooled pulse specifically tests Delta_A < 0 yet Delta_S_gen > 0!
        cooled = [p for p in pulses if p["pulse"] == "cooled_negative_energy_pulse_dA_lt_0"][0]
        self.assertLess(cooled["Delta_A_over_4Gh"], -0.5)
        self.assertGreater(cooled["Delta_S_gen"], 0.5)

        tampers = self.sec4["negative_tampers"]
        self.assertTrue(tampers["T4a_drop_modular_area_constraint"]["violates_gsl"])
        self.assertLess(tampers["T4a_drop_modular_area_constraint"]["hot_pulse_Delta_S_bulk_only"], -0.1)
        self.assertTrue(tampers["T4b_corrupt_modular_beta"]["violates_traciality_and_gsl"])
        self.assertGreater(tampers["T4b_corrupt_modular_beta"]["corrupted_traciality_err"], 0.01)
        self.assertLess(tampers["T4b_corrupt_modular_beta"]["cooled_pulse_corrupted_dS"], -0.1)

    def test_13_json_artifact_and_hygiene_when_present(self) -> None:
        # Check strict naming hygiene across all deliverables
        banned = "\x6f\x72\x78"
        for fname in ("corner_action_derivation.py", "test_corner_action_derivation.py", "report.md", "results_corner_action_derivation.json"):
            fpath = HERE / fname
            if fpath.exists():
                txt = fpath.read_text(encoding="utf-8").lower()
                self.assertNotIn(banned, txt, msg=f"Forbidden token found in {fname}")

        json_path = HERE / "results_corner_action_derivation.json"
        if json_path.exists():
            data = json.loads(json_path.read_text(encoding="utf-8"))
            cad._assert_all_finite_json(data)
            self.assertTrue(data["metadata"]["overall_pass"])
            self.assertEqual(
                data["metadata"]["deliverable_sha256"]["corner_action_derivation.py"],
                cad._sha256_file(HERE / "corner_action_derivation.py"),
            )
            if "test_corner_action_derivation.py" in data["metadata"]["deliverable_sha256"]:
                self.assertEqual(
                    data["metadata"]["deliverable_sha256"]["test_corner_action_derivation.py"],
                    cad._sha256_file(HERE / "test_corner_action_derivation.py"),
                )


if __name__ == "__main__":
    unittest.main(verbosity=2)
