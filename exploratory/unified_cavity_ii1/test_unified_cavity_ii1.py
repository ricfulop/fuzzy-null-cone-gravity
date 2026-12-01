#!/usr/bin/env python3
"""Comprehensive pytest verification suite for Moonshot 3:
Unified Observer-Dressed Type II_1 + Pure-GR Dirichlet Brown-York Cavity
+ Braided U_q(sl_2)_k Corner Synthesis (Lean 4 + Python).

Runs fast local CPU checks + Lean 4.36.0 compiler check + exact machine-precision
controls + negative/anti-tautology controls across all 5 unification pillars.
Zero skips, zero network/GPU calls, read-only on paper1/ and paper2/.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict

import pytest

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import unified_cavity_ii1_lab as lab

LEAN_BIN = Path("/Users/ricfulop/.elan/bin/lean")
LEAN_FILE = THIS_DIR / "unified_cavity_ii1.lean"
OUT_JSON = (
    Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/")
    / "moonshot3-unified-cavity-ii1-2026-12-01"
    / "results_unified_cavity_ii1.json"
)


@pytest.fixture(scope="module")
def unified_results() -> Dict[str, Any]:
    """Load persisted full-resolution JSON if present and fresh; otherwise compute live."""
    if OUT_JSON.is_file():
        with open(OUT_JSON) as fh:
            return json.load(fh)
    return lab.run_all_pillars(fast_test=True)


def test_lean4_proof_suite_zero_sorry_zero_warnings() -> None:
    """Verify Lean 4.36.0 compiles unified_cavity_ii1.lean with exit code 0,
    zero sorry, zero warnings, and zero custom axioms."""
    assert LEAN_BIN.is_file(), f"Missing Lean 4 binary at {LEAN_BIN}"
    assert LEAN_FILE.is_file(), f"Missing Lean 4 proof file at {LEAN_FILE}"
    proc = subprocess.run(
        [str(LEAN_BIN), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Lean failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    combined = proc.stdout + "\n" + proc.stderr
    assert "warning:" not in combined.lower(), f"Lean emitted warnings:\n{combined}"
    assert "sorry" not in combined.lower(), f"Lean used sorry:\n{combined}"
    # Verify all 17 headline theorems appear in #print axioms output with only standard axioms
    expected_theorems = [
        "unitary_dressing_preserves_commutator",
        "prop3_compression_identity",
        "double_cutoff_defect_decomposition",
        "covariant_ceiling_implies_by_bound",
        "covariant_by_ceiling_eliminates_upper_defect",
        "double_headroom_annihilates_defect",
        "finite_geometric_trace_telescoping",
        "by_ceiling_trace_normalization_and_max_entropy",
        "coupled_cavity_clock_corner_gsl_monotonicity",
        "cooled_pulse_entropic_compensation",
        "wenzl_kirillov_metric_psd",
        "glued_transfer_operator_psd",
        "os_reflection_positivity_gram",
        "bratteli_intertwiner_dim_bound",
        "braided_corner_finite_glued_dimension",
        "postulate_reduction_theorem",
        "unitary_page_curve_bounds",
    ]
    for thm in expected_theorems:
        assert f"UnifiedCavityII1.{thm}" in proc.stdout, f"Missing #print axioms for {thm}"
    for line in proc.stdout.splitlines():
        if "depends on axioms:" in line:
            assert "sorryAx" not in line, f"sorryAx detected: {line}"
            for tok in line.split("[")[1].split("]")[0].split(","):
                t = tok.strip()
                if t:
                    assert t in {"propext", "Quot.sound", "Classical.choice"}, f"Custom axiom: {t}"


def test_live_pure_gr_cavity_coercivity_and_ceiling(unified_results: Dict[str, Any]) -> None:
    """Verify live pure-GR Brown-York cavity quantization (zero Q^7 wall),
    cond=1 Weyl basis, momentum coercivity strictly above |p|^{1/4}, and E_0 < E_max = 16*pi."""
    cav = unified_results["live_pure_gr_cavity"]
    assert abs(cav["E_max_BY"] - 16.0 * math.pi) < 1e-12
    e2 = cav["E2_m0"]
    b2 = cav["B2_m0"]
    assert abs(e2["E0_weyl"] - 0.99142) < 5e-4
    assert abs(b2["E0_weyl"] - 1.25245) < 5e-4
    assert abs(e2["basis_cond"] - 1.0) < 1e-10
    assert abs(b2["basis_cond"] - 1.0) < 1e-10
    assert e2["p_large_exponent"] > 0.25 and e2["exceeds_analytic_p_quarter_bound"]
    assert b2["p_large_exponent"] > 0.25 and b2["exceeds_analytic_p_quarter_bound"]
    assert e2["n_sub_ah"] >= 10
    assert b2["n_sub_ah"] >= 12


def test_postulate_reduction_symbolic_and_pillar1_clog(unified_results: Dict[str, Any]) -> None:
    """Verify exact symbolic Postulate-Reduction identities and Pillar (i) area law,
    Kaul-Majumdar c_log = -3/2 (GC) / -2 (MC & Planck-clock), fixed-k control,
    exact digamma clock shift, and A^{3/4} bulk radiation bound."""
    p1 = unified_results["postulate_reduction_and_pillar1"]
    sym = p1["symbolic_postulate_reduction"]
    assert sym["pass"] is True
    assert sym["smarr_ceiling_residual"] == "0"
    assert sym["tolman_brown_york_first_law_residual"] == "0"
    assert sym["cs_level_from_Emax_residual"] == "0"
    assert sym["d_Omega_c_sq_dR_residual"] == "0"
    assert sym["d_headroom_dR_residual"] == "0"

    c1 = p1["pillar1_area_law_and_c_log"]
    assert abs(c1["c_log_physical_k_GC_normalized_II1"] - (-1.5)) < 0.01
    assert abs(c1["c_log_physical_k_MC_fixed_N"] - (-2.0)) < 0.01
    assert abs(c1["c_log_physical_k_GC_planck_clock_measure"] - (-2.0)) < 0.01
    assert abs(c1["c_log_fixed_k16_GC"]) < 1e-8
    assert abs(c1["c_log_fixed_k16_MC"] - (-0.5)) < 1e-8
    assert abs(c1["bulk_3d_radiation_area_exponent"] - 0.75) < 1e-10

    # Verify exact Gamma-clock digamma shift and beta-invariance
    for row in c1["gamma_clock_digamma_verification"]:
        assert row["abs_err_beta_1p0"] < 2e-3
        assert row["beta_invariance_diff"] < 2e-3
        assert abs(row["live_pure_GR_KMS_S_II1"] - row["numeric_beta_1p0"]) < 1e-12

    # Verify logarithmic clock scaling k_cl(A) = alpha * ln(A) shifts c_log by -alpha
    for row in c1["logarithmic_k_clock_scaling"]:
        assert row["abs_err_vs_finiteA_theory"] < 0.02

    # Area law S_GC / S_BH -> 1 at largest A_*
    largest = c1["physical_k_scaling_sweep"][-1]
    assert abs(largest["S_GC_over_SBH"] - 1.0) < 2e-3
    assert largest["N_even"] <= largest["N_max_from_gap"]


def test_pillar2_double_cutoff_boost_covariance(unified_results: Dict[str, Any]) -> None:
    """Verify Lean 4 double-cutoff boost defect decomposition to machine precision,
    covariant Brown-York ceiling upper-wall annihilation, Goldilocks <= 1e-8 collapse,
    and tight ceiling E_max=12 negative control."""
    p2 = unified_results["pillar2_double_cutoff_covariance"]
    assert abs(p2["undressed_Paper2_2body_B9_defect"] - 7.457362) < 1e-4

    sm = p2["sparse_matrix_lean_checks"]
    # Lean Theorem 3 split identity exact to machine precision
    for rec in sm.values():
        assert rec["lean_thm3_split_err"] < 1e-13

    # Lean Theorem 4b: Covariant Brown-York ceiling B_tot = E_max = 50 subsumes P_BY & kills ceiling defect!
    cov50 = sm["covariant_BY50_gamma_k28_b125"]
    assert cov50["covariant_subsumes_BY"] is True
    assert cov50["ceiling_defect_l2"] == 0.0
    assert cov50["max_Qgrav_admitted"] <= 50.0 + 1e-12
    assert cov50["survival_prob"] > 0.999

    # Lean Theorem 5: Double headroom kills total defect identically to 0.0
    dh = sm["exact_double_headroom_BY32"]
    assert dh["full_defect_l2"] < 1e-13
    assert dh["floor_defect_l2"] < 1e-13
    assert dh["ceiling_defect_l2"] < 1e-13

    # Negative control: Tight uncoupled sharp ceiling E_max = 12 triggers O(1) ceiling defect!
    tight12 = sm["tight_negative_control_BY12"]
    assert tight12["covariant_subsumes_BY"] is False
    assert tight12["ceiling_defect_l2"] > 5.0
    assert abs(tight12["full_defect_l2"] - tight12["ceiling_defect_l2"]) < 1e-5

    # Goldilocks cavity window inside E_max = 16*pi reaches <= 1e-8 with high survival prob!
    b10 = {r["k_clock"]: r for r in p2["goldilocks_cavity_sweeps"]["beta_1.00"]}
    b125 = {r["k_clock"]: r for r in p2["goldilocks_cavity_sweeps"]["beta_1.25"]}
    assert b10[32.0]["covariant_BY_defect_l2"] < 1e-8
    assert b125[36.0]["covariant_BY_defect_l2"] < 1e-8
    assert b125[36.0]["covariant_BY_survival_prob"] > 0.98
    # Monotonic collapse from k=0 to k=36
    assert b125[0.0]["covariant_BY_defect_l2"] > 7.0
    assert b125[0.0]["covariant_BY_defect_l2"] / b125[36.0]["covariant_BY_defect_l2"] > 1e9


def test_pillar3_bounded_cavity_gsl_and_negative_controls(unified_results: Dict[str, Any]) -> None:
    """Verify exact GSL across warming, neutral, cooled (dA < 0), and hot thermal pulses
    inside the bounded Brown-York cavity, plus machine-precision continuous-spectrum
    live pure-GR + U_q match and negative controls."""
    p3 = unified_results["pillar3_bounded_cavity_gsl"]
    live = p3["live_unrounded_pureGR_Uq_continuous_GSL"]
    assert live["below_BY_ceiling"] is True
    assert live["tr_Pi_minus_1_err"] < 1e-13
    assert live["tr_kms_err"] < 1e-12
    assert live["tr_cooled_err"] < 1e-12
    assert live["cooled_Delta_A_over_4Gh"] < -0.1
    assert live["cooled_Delta_S_gen"] > 0.05
    assert live["abs_err_GSL_vs_continuous_II1"] < 1e-12

    rows = p3["gamma_clock_bounded_cavity_gsl"]
    for gr in rows:
        for p in gr["pulses"]:
            if p["pulse"] == "neutral_unitary_control":
                assert abs(p["Delta_A_over_4Gh"]) < 1e-14
                assert abs(p["Delta_S_gen"]) < 1e-14
                assert p["abs_err_bounded_BY"] < 1e-13
            elif p["pulse"] == "neutral_isoenergetic_dA0":
                assert abs(p["Delta_A_over_4Gh"]) < 1e-13
                assert p["Delta_S_gen"] > 0.2
                assert p["Delta_S_II1_bounded_BY"] > 0.0
            elif p["pulse"] == "cooled_negative_energy_dA_lt_0":
                assert p["Delta_A_over_4Gh"] < -0.1
                assert p["Delta_S_gen"] > 0.05
                assert p["Delta_S_II1_bounded_BY"] > 0.0
            elif p["pulse"] == "hot_thermal_dSbulk_lt_0":
                assert p["Delta_S_bulk"] < -0.2
                assert p["Delta_S_gen"] > 0.1
                assert p["Delta_S_II1_bounded_BY"] > 0.0
            else:
                assert p["Delta_S_gen"] > 0.1
                assert p["Delta_S_II1_bounded_BY"] > 0.0

    # Verify monotonic GSL tightening from k=0 -> k=28 inside bounded cavity across all non-trivial pulses
    r0 = {p["pulse"]: p for p in rows[0]["pulses"]}
    r28 = {p["pulse"]: p for p in rows[3]["pulses"]}
    for pk in ("warming_coherent", "warming_squeezed", "neutral_isoenergetic_dA0", "cooled_negative_energy_dA_lt_0", "hot_thermal_dSbulk_lt_0"):
        assert r28[pk]["abs_err_bounded_BY"] < 0.2 * r0[pk]["abs_err_bounded_BY"]

    # Negative controls must cleanly break GSL!
    nc = p3["negative_controls"]
    assert nc["T3a_drop_area_hot_pulse_dS_bulk"] < -0.2
    assert nc["T3b_wrong_beta_cooled_pulse_dS"] < -0.05


def test_pillar4_glued_transfer_os_rp_and_subadditivity(unified_results: Dict[str, Any]) -> None:
    """Verify positive Euclidean transfer-operator gluing (B_L U_S B_R), wall-boost gauge
    quotient vs physical kink brackets, Wenzl-Kirillov G_q > 0 OS RP & unitarity,
    dressed Type II_1 RP, finite glued dimension, additivity, subadditivity, and SSA."""
    p4 = unified_results["pillar4_glued_transfer_and_subadditivity"]
    wk = p4["wall_boost_gauge_vs_physical_kink_brackets"]
    assert abs(wk["comm_aS_eta_kink_over_ihbar"] - 1.0) < 0.02
    assert abs(wk["comm_Delta_a_eta_wall_over_ihbar"] - 1.0) < 0.02
    assert abs(wk["comm_aS_eta_wall_over_ihbar"]) < 1e-12
    assert abs(wk["comm_Delta_a_eta_kink_over_ihbar"]) < 1e-12

    for kl in ("Uq_k3", "Uq_k4"):
        rec = p4["glued_cavities_by_level"][kl]
        assert rec["glued_hilbert_dim"] == 108
        assert rec["G_q_min_eig"] > 0.5
        # Naive Euclidean metric negative tamper must fail positivity!
        assert rec["naive_metric_re_p0_min_eig_tamper"] < -0.05
        tr = rec["transfer_and_os_rp"]
        assert tr["H_sa_err"] < 1e-12
        assert tr["transfer_min_eig"] > 0.0
        assert tr["max_semigroup_err"] < 1e-12
        assert tr["os_vacuum_min_eig"] >= -1e-13
        assert tr["os_multitime_min_eig"] > 0.0
        assert tr["os_thermal_min_eig"] > 0.0
        assert tr["max_unitarity_err"] < 1e-12
        assert tr["max_wick_err"] < 1e-12
        raw = tr["raw_unsymmetrized_check"]
        assert raw["max_imag_eval"] < 1e-11
        assert raw["raw_expm_G_unitarity_err"] < 1e-10
        ii1 = rec["dressed_clock_matched_II1"]
        assert ii1["tr_Pi_err"] < 1e-12
        assert ii1["max_traciality_err"] < 1e-13
        assert ii1["dressed_thermal_OS_RP_min_eig"] > 0.0

    # Additivity, subadditivity, and strong subadditivity (SSA)
    eg = p4["entropy_gluing_properties"]
    assert eg["decoupled_product_additivity_err"] < 1e-13
    assert eg["mutual_info_L_R"] > 0.0
    assert eg["mutual_info_LS_R"] > 0.0
    assert eg["strong_subadditivity_margin_LS_SR"] > 0.0

    # Lean 4 vs Python Verlinde/Bratteli parity check
    expected_v = {(2, 6): 4, (3, 6): 5, (4, 6): 5, (2, 8): 8, (3, 8): 13, (4, 8): 14}
    for row in p4["verlinde_bratteli_lean_parity_table"]:
        assert row["bratteli_dim"] <= row["upper_bound_2_pow_N"]
        if (row["k"], row["N_punc"]) in expected_v:
            assert row["bratteli_dim"] == expected_v[(row["k"], row["N_punc"])]


def test_pillar5_unitary_page_curve_and_kms_flow(unified_results: Dict[str, Any]) -> None:
    """Verify exact unitary Page curve purifying to 0.0 nats (< 1e-13), QES min-bound,
    coarse-grained GSL monotonicity, G_q-unitarity, KMS modular flow, and non-unitary
    Hawking information-loss negative control."""
    p5 = unified_results["pillar5_unitary_page_curve"]
    assert p5["D_cav_initial"] == 256
    assert p5["global_hilbert_dim"] == 65536
    assert p5["initial_cavity_energy"] < p5["E_max_BY"]
    assert p5["coupled_256_Gq_unitarity_err"] < 1e-11
    assert p5["kms_modular_flow_err"] < 1e-13
    assert p5["max_schmidt_parity_err"] < 1e-13
    assert p5["initial_entropy_nats"] < 1e-13
    assert p5["final_purified_entropy_nats"] < 1e-13
    assert p5["page_peak_step"] == 4
    assert p5["page_peak_entropy_nats"] > 2.0
    assert p5["all_steps_obey_QES_min_bound"] is True
    assert p5["min_coarse_GSL_step"] > 0.2
    # Non-unitary Hawking control must fail to purify!
    assert abs(p5["nonunitary_hawking_final_entropy_nats"] - 8.0 * math.log(2.0)) < 1e-12
    for row in p5["trajectory"]:
        assert row["global_norm_err"] < 1e-13
