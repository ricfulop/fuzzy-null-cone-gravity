#!/usr/bin/env python3
"""Local CPU unit test suite for Sprint 2 Front 4 (observer-dressed Type II_1 resolution).

Runs live algebraic, exact tensor-product, fiberwise, 2,497-state Wigner-6j,
and M=8 Type II_1 GSL checks on local CPU with zero Modal launches.
"""

from __future__ import annotations

import json
import re
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAPER2_ROOT = HERE.parents[2]
VERIF_ROOT = PAPER2_ROOT / "verification"
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(VERIF_ROOT) not in sys.path:
    sys.path.insert(0, str(VERIF_ROOT))

import observer_dressed_covariance as odc  # noqa: E402
import projection_and_constraint_defects as pcd  # noqa: E402


class TestObserverDressedProp3(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.modal_loaded_at_import = "modal" in sys.modules
        cls.results_path = HERE / "results_observer_dressed_prop3.json"
        cls.lean_path = HERE / "observer_dressed_prop3.lean"
        with open(cls.results_path, encoding="utf-8") as fh:
            cls.saved = json.load(fh)

        # Build live 1-body (j_max=10) and 2-body IR (j_sub=5, (j1=2, j2=3)) spin-2 GN systems
        def om_k1(j: int) -> float:
            return 1.0 + 0.5 * (j - 1) * (j + 2)

        b1, _, (_, _, Lz1), (Kx1, Ky1, _) = pcd.build_spin2_gelfand_naimark_generators(10)
        om1 = np.array([om_k1(j) for (j, _) in b1], dtype=float)
        idx_1_j5 = np.where([j == 5 for (j, _) in b1])[0]
        D1_B15 = odc.exact_discrete_defect(Kx1, Ky1, om1 <= 15.0 + 1e-12)
        U1_svd, _, _ = np.linalg.svd(D1_B15[np.ix_(idx_1_j5, idx_1_j5)])
        psi1_j5 = np.zeros(len(b1), dtype=complex)
        psi1_j5[idx_1_j5] = U1_svd[:, 0]
        cls.om1, cls.Kx1, cls.Ky1, cls.Lz1, cls.psi1_j5 = om1, Kx1, Ky1, Lz1, psi1_j5
        cls.D1_B15 = D1_B15

        b2, _, (_, _, Lz2), (Kx2_s, Ky2_s, _) = pcd.build_spin2_gelfand_naimark_generators(5)
        d2 = len(b2)
        I2 = np.eye(d2, dtype=complex)
        cls.Kx2 = np.kron(Kx2_s, I2) + np.kron(I2, Kx2_s)
        cls.Ky2 = np.kron(Ky2_s, I2) + np.kron(I2, Ky2_s)
        cls.Lz2 = np.kron(Lz2, I2) + np.kron(I2, Lz2)
        cls.om2 = np.array([om_k1(j1) + om_k1(j2) for (j1, _) in b2 for (j2, _) in b2], dtype=float)
        idx_23 = np.where([j1 == 2 and j2 == 3 for (j1, _) in b2 for (j2, _) in b2])[0]
        cls.D2_B9 = odc.exact_discrete_defect(cls.Kx2, cls.Ky2, cls.om2 <= 9.0 + 1e-12)
        U2_svd, _, _ = np.linalg.svd(cls.D2_B9[np.ix_(idx_23, idx_23)])
        cls.psi2_worst23 = np.zeros(len(cls.om2), dtype=complex)
        cls.psi2_worst23[idx_23] = U2_svd[:, 0]

    def test_01_zero_modal_and_lean4_theorems_present(self) -> None:
        self.assertFalse(self.modal_loaded_at_import)
        self.assertNotIn("modal", sys.modules)
        lean_src = self.lean_path.read_text(encoding="utf-8")
        # Strip /- ... -/ block comments and -- line comments before checking for sorry/custom axioms
        stripped = re.sub(r"/-.*?-/", "", lean_src, flags=re.S)
        stripped = re.sub(r"--[^\n]*", "", stripped)
        self.assertIsNone(re.search(r"\bsorry\b", stripped))
        self.assertIsNone(re.search(r"\baxiom\b", stripped))
        for thm in (
            "unitary_dressing_preserves_commutator",
            "dressed_commuting_projector_zero_defect",
            "prop3_compression_identity",
            "typeII1_floor_defect_decomposition",
            "clock_headroom_annihilates_floor_defect",
        ):
            self.assertIn(thm, stripped)

    def test_02_baseline_typeII_inf_closure_and_anti_tautology(self) -> None:
        # Exact Paper II Prop 3 baseline anchors
        prop3_base = pcd.evaluate_prop3_lorentz_compression_defect()
        d23_b9 = [r["defect_on_j1_2_j2_3"] for r in prop3_base["two_body_total_budget_leakage"] if abs(r["B"] - 9.0) < 1e-9][0]
        self.assertAlmostEqual(d23_b9, 50.0 / 7.0, places=6)
        j5_row = [r for r in prop3_base["single_body_shell_scan"] if r["j_cut"] == 5][0]
        self.assertAlmostEqual(j5_row["boundary_shell_defect"], 160.0 / 11.0, places=6)

        undr_b9_worst = float(np.linalg.norm(self.D2_B9 @ self.psi2_worst23))
        self.assertAlmostEqual(undr_b9_worst, self.saved["paper2_baseline"]["worst23_B9_defect"], places=6)
        self.assertGreater(undr_b9_worst, 7.45)

        undr_1body_j5 = float(np.linalg.norm(self.D1_B15 @ self.psi1_j5))
        self.assertAlmostEqual(undr_1body_j5, self.saved["paper2_baseline"]["1body_j5_B15_defect"], places=6)

        # Full sparse tensor-product verification in Type II_infty & tight-B Type II_1
        q_mat = np.arange(-25.0, 50.0, 1.0)
        fq_mat = odc.make_clock_profile(q_mat, "gaussian_pos", q0=20.0, sigma=2.0)
        fq_mat[q_mat > 30.0] = 0.0
        fq_mat /= np.linalg.norm(fq_mat)
        inf_23 = odc.full_tensor_matrix_verify(
            self.om2, self.Kx2, self.Ky2, self.Lz2, q_mat, self.psi2_worst23, fq_mat, B_tot=55.0, enforce_ge0=False
        )
        self.assertLess(inf_23["full_state_defect_l2"], 1e-12)
        self.assertLess(inf_23["full_lorentz_comm_err"], 1e-13)

        inf_1b = odc.full_tensor_matrix_verify(
            self.om1, self.Kx1, self.Ky1, self.Lz1, q_mat, self.psi1_j5, fq_mat, B_tot=65.0, enforce_ge0=False
        )
        self.assertLess(inf_1b["full_state_defect_l2"], 1e-12)

        # Anti-tautology U=I control restores exact Paper II sharp cutoff defect
        self.assertAlmostEqual(
            float(np.linalg.norm(odc.exact_discrete_defect(self.Kx2, self.Ky2, self.om2 <= 12.0 + 1e-12) @ self.psi2_worst23)),
            self.saved["paper2_baseline"]["worst23_B12_defect"],
            places=6,
        )

        fq_b30 = odc.make_clock_profile(q_mat, "gaussian_pos", q0=15.0, sigma=1.5)
        fq_b30[(q_mat < 6.0) | (q_mat > 21.0)] = 0.0
        fq_b30 /= np.linalg.norm(fq_b30)
        tight_II1 = odc.full_tensor_matrix_verify(
            self.om2, self.Kx2, self.Ky2, self.Lz2, q_mat, self.psi2_worst23, fq_b30, B_tot=30.0, enforce_ge0=True
        )
        self.assertLess(tight_II1["full_state_defect_l2"], 1e-12)

        # Anti-tautology: zero clock headroom (q0=0) restores O(1) wall leakage
        q_fine = np.arange(0.0, 45.0, 0.25)
        fq_q0 = odc.make_clock_profile(q_fine, "gaussian_pos", q0=0.0, sigma=1.5)
        fib_q0 = odc.fiberwise_boost_defect_state(
            self.psi2_worst23, self.om2, self.Kx2, self.Ky2, q_fine, fq_q0, B_tot=80.0, enforce_ge0=True
        )
        self.assertGreater(fib_q0["state_defect_l2"], 7.0)

    def test_03_matrix_fiber_parity_and_simultaneous_gsl_tightening(self) -> None:
        q_mat = np.arange(-10.0, 40.0, 1.0)
        fq_q2 = odc.make_clock_profile(q_mat, "gaussian_pos", q0=2.0, sigma=1.5)
        fq_q2[q_mat > 12.0] = 0.0
        fq_q2 /= np.linalg.norm(fq_q2)
        m_q2 = odc.full_tensor_matrix_verify(
            self.om2, self.Kx2, self.Ky2, self.Lz2, q_mat, self.psi2_worst23, fq_q2, B_tot=55.0, enforce_ge0=True
        )
        f_q2 = odc.fiberwise_boost_defect_state(
            self.psi2_worst23, self.om2, self.Kx2, self.Ky2, q_mat, fq_q2, B_tot=55.0, enforce_ge0=True
        )
        self.assertLess(abs(m_q2["full_state_defect_l2"] - f_q2["state_defect_l2"]), 1e-12)

        # Live Wave 5 M=8 Type II_1 GSL test at beta=1.0 across k in {0, 4, 16, 28}
        gsl = odc.verify_shifted_typeII1_gsl_preservation(
            self.psi2_worst23, self.om2, self.Kx2, self.Ky2
        )["gamma_clock_gsl_rows"]
        self.assertEqual([r["k_shape"] for r in gsl], [0.0, 4.0, 16.0, 28.0])
        for gr in gsl:
            for p in gr["pulses"]:
                self.assertLess(abs(p["trace_check"] - 1.0), 1e-11)
                self.assertGreater(p["Delta_S_gen"], 0.0)
                self.assertGreater(p["Delta_S_II1"], 0.0)
        # Cooled negative-energy pulse satisfies Delta A < 0 yet Delta S_gen > 0
        cooled = [p for p in gsl[-1]["pulses"] if p["pulse"] == "cooled_dA_neg"][0]
        self.assertLess(cooled["Delta_A_over_4G"], -0.3)
        self.assertGreater(cooled["Delta_S_gen"], 0.2)

        # Monotonic simultaneous boost-defect crush AND GSL tightening
        ratio_crush = gsl[0]["defect_2body_j23_same_beta"] / gsl[-1]["defect_2body_j23_same_beta"]
        self.assertGreater(ratio_crush, 8.0e7)
        for i in range(len(gsl) - 1):
            self.assertLess(gsl[i + 1]["defect_2body_j23_same_beta"], gsl[i]["defect_2body_j23_same_beta"])
            for p_hi, p_lo in zip(gsl[i + 1]["pulses"], gsl[i]["pulses"]):
                self.assertLess(p_hi["abs_err_GSL_vs_II1"], p_lo["abs_err_GSL_vs_II1"])

    def test_04_live_prop2_wigner6j_resolvent_and_fft_check(self) -> None:
        prop2_sys = odc.build_wigner6j_prop2_system()
        self.assertEqual(prop2_sys["n_ext"], 2497)
        p2d = odc.evaluate_prop2_dressed_resolvent(prop2_sys)
        fft = p2d["fft_matrix_cross_check_B13"]
        self.assertGreater(fft["undressed_B9_QH_leak"], 0.3)
        self.assertLess(fft["typeII_inf_B40_QH_leak"], 1e-8)
        self.assertLess(fft["typeII1_q0_14_sig2_QH_leak"], 0.03)
        gs = p2d["typeII1_gaussian_clock_scan"]
        self.assertLess(gs[-1]["rms_Sigma_P"], 2e-3)
        self.assertLess(abs(gs[-1]["mean_missed_E_shift"]), 1e-4)

    def test_05_saved_results_consistency(self) -> None:
        for sec in (
            "paper2_baseline",
            "full_tensor_matrix_verification",
            "grid_convergence",
            "gauss_headroom_scans",
            "boltzmann_wall_scan",
            "gamma_thermal_clock_scan",
            "target2_fixed_frame_comparison",
            "prop2_dressed_resolvent",
            "typeII1_gsl_preservation",
        ):
            self.assertIn(sec, self.saved)


if __name__ == "__main__":
    unittest.main(verbosity=2)
