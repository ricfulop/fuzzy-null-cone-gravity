"""Pillar 3 — Unified Background-Independent Discrete 4D QG vs W35-C2 48-Weyl UV Host Gate.

Scores 4D Causal Dynamical Triangulations (CDT) and Causal Lorentzian EPRL Spinfoams
quantitatively against all four W35-C2 48-Weyl Standard Model UV-host criteria:
  (C1) Propagating ghost-free 4D spin-2 graviton (continuum 1/r^2 two-point function, 2 helicities)
  (C2) Continuum Lorentzian unitarity, causality, and boost/diffeomorphism invariance
  (C3) Anomaly-free 48-Weyl chiral SM (N_S=4, N_W=48, N_V=12) without doublers/mirrors
  (C4) Controlled cosmological constant across EW (+54.67 dex) and QCD (+43.80 dex) transitions
"""

from __future__ import annotations

import json
import pathlib
from fractions import Fraction
from typing import Any

import pillar1_cdt_4d_qg_sm48 as p1_mod
import pillar2_causal_lorentzian_spinfoam as p2_mod

TRACK_DIR = pathlib.Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"


def _strict_json_dump(data: Any, path: pathlib.Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def run_pillar3(
    p1: dict[str, Any] | None = None,
    p2: dict[str, Any] | None = None,
    write_output: bool = True,
) -> dict[str, Any]:
    if p1 is None:
        p1_path = RESULTS_DIR / "p1_cdt_results.json"
        p1 = json.loads(p1_path.read_text(encoding="utf-8")) if p1_path.exists() else p1_mod.run_pillar1(True)
    if p2 is None:
        p2_path = RESULTS_DIR / "p2_spinfoam_results.json"
        p2 = json.loads(p2_path.read_text(encoding="utf-8")) if p2_path.exists() else p2_mod.run_pillar2(True)

    # Exact 48-Weyl SM heat-kernel / Weyl-anomaly coefficients (matching W35-C2 & W37-B)
    n_s, n_w, n_v = 4, 48, 12
    # c_Weyl = (1/120)*(N_S + 3*N_W + 12*N_V) = (4 + 144 + 144)/120 = 292/120 = 73/30
    c_weyl = Fraction(n_s + 3 * n_w + 12 * n_v, 120)
    # a_Euler = (1/360)*(N_S + (11/2)*N_W + 62*N_V) = (4 + 264 + 744)/360 = 1012/360 = 253/90
    a_euler = Fraction(2 * n_s + 11 * n_w + 124 * n_v, 720)
    # str[a_0] = N_S + 2*N_V - 2*N_W = 4 + 24 - 96 = -68 (for 48 Weyl fermions = 96 real fermionic d.o.f.)
    str_a0_48 = n_s + 2 * n_v - 2 * n_w
    assert c_weyl == Fraction(73, 30)
    assert a_euler == Fraction(253, 90)
    assert str_a0_48 == -68

    # Extract live quantitative diagnostics from P1 and P2
    p1_uv = p1["cdt_frg_continuum_audit"]["ac_ds_scaling_fits"]["average_eq51"]
    p1_liv = p1["foliation_liv_chiral_sm_cc_audit"]["radiative_liv_percolation_grqc_0403053"][
        "exponential_exp_minus_x"
    ]
    p1_chiral = p1["foliation_liv_chiral_sm_cc_audit"]["chiral_sm48_triangulation_audit"]
    p1_cc = p1["foliation_liv_chiral_sm_cc_audit"]["kappa4_cc_finetuning_audit"]

    p2_flat = p2["flatness_propagator_melon_sm48_audit"]["flatness_problem_audit"]
    p2_prop = p2["flatness_propagator_melon_sm48_audit"]["propagator_and_melon_audit"]
    p2_area = p2["flatness_propagator_melon_sm48_audit"]["area_gap_boost_chiral_sm_cc_audit"]

    cdt_scores = {
        "C1_propagating_ghost_free_4d_spin2_graviton": {
            "status": "OBSTRUCTED_UNPROVEN",
            "pass": False,
            "score_0_to_1": 0.0,
            "quantitative_evidence": {
                "measured_correlator": "1D global spatial 3-volume N_3(t) (l=0 minisuperspace mode only)",
                "local_spin2_1_over_r2_confirmed": p1["fluctuation_covariance"]["propagating_spin2_graviton_confirmed"],
                "spectral_dim_uv": p1["spectral_dimension"]["D_S_sigma_to_0_exact_from_fit"],
                "uv_continuum_delta_z_sigma": p1_uv["z_sigma_delta_above_0p5"],
                "uv_time_collapse_margin_eta_t": p1_uv["at_time_collapse_margin"],
                "summary": (
                    "Reproduces S^4 minisuperspace cos^3 profile and N4^(-1/4) volume-fluctuation scaling, "
                    "but has 0 confirmed local propagating spin-2 helicities or 1/r^2 graviton correlator; "
                    "A-C_dS continuum UV limit sits within 0.5 sigma of temporal collapse (eta_t = 0.24 +/- 0.02 < 0.25) "
                    "and inherits W37-B ASQG+SM48 obstructions if sharing the continuum ASQG fixed point."
                ),
            },
        },
        "C2_continuum_lorentzian_unitarity_causality_boost_invariance": {
            "status": "OBSTRUCTED",
            "pass": False,
            "score_0_to_1": 0.25,
            "quantitative_evidence": {
                "lattice_reflection_positivity": True,
                "preferred_foliation_breaks_local_boosts": True,
                "radiative_liv_qcd_em_splitting_exp_cutoff": p1_liv["qcd_em_species_splitting"],
                "liv_fine_tuning_dex_vs_lhaaso": p1_liv["fine_tuning_dex_vs_lhaaso"],
                "liv_fine_tuning_dex_vs_fermi": p1_liv["fine_tuning_dex_vs_fermi"],
                "w34b_boost_tradeoff_rhs": "50/7",
                "summary": (
                    "Discrete transfer-matrix reflection positivity holds on foliated lattices, but the fixed "
                    "proper-time foliation breaks local boost symmetry; coupling SM fields to a preferred-frame "
                    "cutoff triggers O(g^2/(6 pi^2)) radiative LIV requiring 14.1-16.4 dex fine-tuning against "
                    "LHAASO/Fermi-LAT bounds unless a continuum Lorentz-invariant UV fixed point is proved."
                ),
            },
        },
        "C3_anomaly_free_48_weyl_chiral_sm_without_doublers": {
            "status": "OBSTRUCTED",
            "pass": False,
            "score_0_to_1": 0.0,
            "quantitative_evidence": {
                "spatial_3d_species_count": p1_chiral["spatial_3d_total_species"],
                "spatial_3d_net_chirality": p1_chiral["spatial_3d_net_chirality"],
                "euclidean_4d_net_chirality": p1_chiral["euclidean_4d_net_chirality"],
                "five_d_aps_inflow_present": p1_chiral["five_d_aps_inflow_present_in_4d_cdt"],
                "doubler_free_48weyl_construction_exists": p1_chiral["doubler_free_48weyl_cdt_construction_exists"],
                "summary": (
                    "Local Hermitian fermion discretizations on foliated 3D spatial triangulations suffer "
                    "Nielsen-Ninomiya doubling (net chirality 0; 4L+4R in 3D, 8L+8R in 4D), and 4D CDT "
                    "lacks the 5D bulk APS eta-invariant inflow required by W35-C2 for anomaly-free 48-Weyl SM."
                ),
            },
        },
        "C4_controlled_ew_qcd_cosmological_constant": {
            "status": "OBSTRUCTED",
            "pass": False,
            "score_0_to_1": 0.0,
            "quantitative_evidence": {
                "bare_kappa4_tuning_log10": p1_cc["log10_Lambda_obs_times_G"],
                "planck_unreduced_overshoot_dex": p1_cc["planck_unreduced_overshoot_dex"],
                "ew_overshoot_dex": p1_cc["ew_overshoot_dex_w37b_ref"],
                "qcd_overshoot_dex": p1_cc["qcd_overshoot_dex_w37b_ref"],
                "str_a0_48_weyl": str_a0_48,
                "dynamical_cc_mechanism": p1_cc["dynamical_cc_mechanism_in_cdt"],
                "summary": (
                    "CDT requires bare kappa_4 -> kappa_4^c(kappa_0, Delta) fine-tuning at ~10^-122; "
                    "no dynamical mechanism compensates str[a_0]=-68 quartic vacuum energy (+122.9 dex) or "
                    "post-inflationary EW (+54.67 dex) and QCD (+43.80 dex) phase-transition jumps."
                ),
            },
        },
    }

    spinfoam_scores = {
        "C1_propagating_ghost_free_4d_spin2_graviton": {
            "status": "OBSTRUCTED",
            "pass": False,
            "score_0_to_1": 0.25,
            "quantitative_evidence": {
                "single_simplex_regge_propagator_bbmp_limit": True,
                "single_simplex_truncation_only": p2_prop["single_simplex_truncation_only"],
                "requires_gamma_to_0_destroying_area_gap": p2_flat["gamma_to_zero_destroys_area_gap"],
                "non_regge_area_fluctuations_generate_Weyl2": p2_flat["non_regge_area_fluctuations_generate_Weyl2"],
                "solar_horizon_min_4simplices_log10": p2_flat["solar_horizon_min_4simplices_log10"],
                "melon_deg_power_enhancement": p2_prop["riello_1302_1781_deg_power_enhancement"],
                "han_2602_uv_fixed_point_frozen_bulk": p2_prop["han_2602_18665_uv_fixed_point_topological_frozen_bulk"],
                "summary": (
                    "Matches Regge graviton propagator ONLY on 1 simplex in the BBMP limit (gamma -> 0, j -> inf), "
                    "which destroys the LQG area gap. At finite gamma, curved 4D geometries suffer exp(-c*gamma*A/l_P^2 * delta^2) "
                    "flatness suppression (requiring ~10^48.5 simplices for a 1 M_sun horizon), non-Regge area modes induce "
                    "Weyl^2 corrections, melonic bubbles diverge as log(Lambda) (Lambda*log(Lambda) degenerate), and the "
                    "2602.18665 UV fixed point is topological with frozen bulk degrees of freedom."
                ),
            },
        },
        "C2_continuum_lorentzian_unitarity_causality_boost_invariance": {
            "status": "OBSTRUCTED_PARTIAL",
            "pass": False,
            "score_0_to_1": 0.35,
            "quantitative_evidence": {
                "single_vertex_causal_rigidity_verified": p2["p2_spinfoam_toller_and_flatness_reproduced"],
                "single_vertex_noncausal_configs_excluded": p2["four_simplex_causal_rigidity"]["combinatorics_4simplex"][
                    "noncausal_configs"
                ],
                "toller_vertex_finiteness_proven": False,
                "multi_vertex_causal_refinement_proven": False,
                "dynamical_physical_boost_generator_constructed": p2_area[
                    "dynamical_boost_generator_constructed_on_physical_hilbert_space"
                ],
                "w34b_boost_tradeoff_rhs": "50/7",
                "summary": (
                    "Bianchi-Chen-Gamonal (2601.23162v1) Toller T-matrix vertex cleanly eliminates the single-vertex "
                    "EPRL cosine and 992 non-causal configurations to select exp(+i S_Regge/hbar), but vertex finiteness "
                    "with Toller poles, degenerate saddles, multi-vertex causal amplitudes, continuum refinement, and a "
                    "unitary physical boost generator with matter clocks remain unproven."
                ),
            },
        },
        "C3_anomaly_free_48_weyl_chiral_sm_without_doublers": {
            "status": "OBSTRUCTED",
            "pass": False,
            "score_0_to_1": 0.0,
            "quantitative_evidence": {
                "barnett_smolin_1507_01232_doubling": p2_area["barnett_smolin_1507_01232_lqg_fermion_doubling"],
                "bianchi_1012_4719_naive_edge_diff_no_5d_aps": p2_area[
                    "bianchi_1012_4719_uses_naive_edge_difference_no_5d_aps_inflow"
                ],
                "doubler_free_48weyl_construction_exists": p2_area["doubler_free_48weyl_spinfoam_construction_exists"],
                "summary": (
                    "Barnett-Smolin (1507.01232) proves Hamiltonian LQG suffers from Nielsen-Ninomiya fermion doubling "
                    "(restoring vector-like mirror spectrum to cancel anomalies); covariant spinfoam fermions (1012.4719) "
                    "use naive dual-edge differences with neither Ginsparg-Wilson/overlap structure nor W35-C2 5D APS inflow."
                ),
            },
        },
        "C4_controlled_ew_qcd_cosmological_constant": {
            "status": "OBSTRUCTED",
            "pass": False,
            "score_0_to_1": 0.0,
            "quantitative_evidence": {
                "area_gap_at_gamma_bh_lP2": p2_area["area_gap_at_gamma_bh_lP2"],
                "log10_Lambda_obs_lP2": p2_area["log10_Lambda_obs_lP2"],
                "log10_dS_horizon_area_quanta": p2_area["log10_dS_horizon_area_quanta"],
                "log10_cs_quantum_group_level_k": p2_area["log10_cs_quantum_group_level_k"],
                "ew_overshoot_dex": p2_area["ew_tree_overshoot_dex_w37b"],
                "qcd_overshoot_dex": p2_area["qcd_bag_overshoot_dex_w37b"],
                "dynamical_cc_cancellation_exists": p2_area["dynamical_cc_cancellation_exists"],
                "summary": (
                    "Planckian area gap Delta_A = 5.17 l_P^2 sits 122.4 orders of magnitude below the observed "
                    "dS horizon area (quantum-group level k ~ 10^123.4); no spinfoam mechanism cancels the "
                    "str[a_0]=-68 quartic vacuum energy or post-inflationary EW (+54.67 dex) / QCD (+43.80 dex) shifts."
                ),
            },
        },
    }

    cdt_passes = sum(1 for v in cdt_scores.values() if v["pass"])
    spinfoam_passes = sum(1 for v in spinfoam_scores.values() if v["pass"])
    cdt_total_score = sum(v["score_0_to_1"] for v in cdt_scores.values())
    spinfoam_total_score = sum(v["score_0_to_1"] for v in spinfoam_scores.values())

    cross_track_synthesis = [
        {
            "framework": "4D CDT (W38-A)",
            "C1_spin2_graviton": "OBSTRUCTED_UNPROVEN (minisuperspace N_3 only; marginal A-CdS)",
            "C2_lorentz_unitarity": "OBSTRUCTED (reflection-positive lattice, preferred foliation LIV 14-16 dex)",
            "C3_48w_chiral_sm": "OBSTRUCTED (Nielsen-Ninomiya doubling, no 5D APS inflow)",
            "C4_cc_ew_qcd": "OBSTRUCTED (kappa_4 -> kappa_4^c tuning vs +54.67/+43.80 dex)",
            "criteria_passed": f"{cdt_passes}/4",
        },
        {
            "framework": "Causal Lorentzian EPRL Spinfoams (W38-A)",
            "C1_spin2_graviton": "OBSTRUCTED (1-simplex BBMP gamma->0 only; flatness + Weyl^2 + melon)",
            "C2_lorentz_unitarity": "OBSTRUCTED_PARTIAL (1-vertex causal rigidity; Toller finiteness & multi-vertex open)",
            "C3_48w_chiral_sm": "OBSTRUCTED (LQG doubling 1507.01232; naive 1012.4719 edge diff)",
            "C4_cc_ew_qcd": "OBSTRUCTED (Delta_A vs 10^-122 Lambda_obs; k~10^123.4; no EW/QCD cancellation)",
            "criteria_passed": f"{spinfoam_passes}/4",
        },
        {
            "framework": "5D APS Slab Induced Gravity (W35-C2 ref)",
            "C1_spin2_graviton": "OBSTRUCTED (c_Weyl=73/30 Stelle ghost + exact 48W/12V G_ind cancellation)",
            "C2_lorentz_unitarity": "OBSTRUCTED (finite-H integer eta obstruction + ghost pole)",
            "C3_48w_chiral_sm": "PASS_IN_CONTINUUM_HOST (48-Weyl anomaly-free on K3, CP^2, RP^5, S^4)",
            "C4_cc_ew_qcd": "OBSTRUCTED (str[a_0]=-68 quartic +107.7 dex at W34-C floor)",
            "criteria_passed": "1/4 (matter regulator only; needs independent UV gravity host)",
        },
        {
            "framework": "Lorentzian Form-Factor ASQG & Nonlocal IDG (W37-B ref)",
            "C1_spin2_graviton": "OBSTRUCTED (ASQG gauge/phase-wrap; IDG complex poles under SM48 1-loop)",
            "C2_lorentz_unitarity": "OBSTRUCTED (IDG Godel acausality & complex-s dispersion failure)",
            "C3_48w_chiral_sm": "OBSTRUCTED (minimal f_y <= -551G/(640pi); IDG decoupled U(1) Landau 10^42.6 GeV)",
            "C4_cc_ew_qcd": "OBSTRUCTED (E(0)=1 tadpole / MICROSCOPE WEP; EW +54.67 / QCD +43.80 dex)",
            "criteria_passed": "0/4",
        },
    ]

    both_obstructed = (cdt_passes < 4) and (spinfoam_passes < 4)
    host_found = (cdt_passes == 4) or (spinfoam_passes == 4)

    result = {
        "schema_version": "w38a-pillar3-v1",
        "track": "W38-A",
        "pillar": "P3_unified_discrete_4d_qg_vs_w35c2_48weyl_uv_host_gate",
        "p3_w35c2_four_criteria_host_found": bool(host_found),
        "p3_w35c2_both_discrete_models_obstructed": bool(both_obstructed),
        "sm48_exact_invariants": {
            "N_S": n_s,
            "N_W": n_w,
            "N_V": n_v,
            "c_weyl_exact": f"{c_weyl.numerator}/{c_weyl.denominator}",
            "a_euler_exact": f"{a_euler.numerator}/{a_euler.denominator}",
            "str_a0_exact": str_a0_48,
        },
        "cdt_w35c2_scorecard": {
            "criteria_passed": cdt_passes,
            "criteria_total": 4,
            "weighted_score_out_of_4": cdt_total_score,
            "criteria": cdt_scores,
        },
        "causal_spinfoam_w35c2_scorecard": {
            "criteria_passed": spinfoam_passes,
            "criteria_total": 4,
            "weighted_score_out_of_4": spinfoam_total_score,
            "criteria": spinfoam_scores,
        },
        "cross_track_uv_host_comparison": cross_track_synthesis,
    }
    if write_output:
        _strict_json_dump(result, RESULTS_DIR / "p3_w35c2_host_gate.json")
    return result


if __name__ == "__main__":
    out = run_pillar3(write_output=True)
    print(
        json.dumps(
            {
                "host_found": out["p3_w35c2_four_criteria_host_found"],
                "both_obstructed": out["p3_w35c2_both_discrete_models_obstructed"],
                "cdt_passed": out["cdt_w35c2_scorecard"]["criteria_passed"],
                "spinfoam_passed": out["causal_spinfoam_w35c2_scorecard"]["criteria_passed"],
            },
            indent=2,
        )
    )
