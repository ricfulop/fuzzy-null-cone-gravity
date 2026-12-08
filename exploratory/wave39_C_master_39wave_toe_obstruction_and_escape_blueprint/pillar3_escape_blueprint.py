"""Pillar 3: Formal Minimal Escape-Condition Blueprint ("The 4D ToE Specification Sheet").

Derives from the machine-audited 16x6 matrix (Pillar 1) and cross-wave scale
audit (Pillar 2):
  1. Master Zero-Survivor Theorem & Even-With-CC-Oracle Zero-Survivor Theorem.
  2. Exact pairwise gate co-pass matrix and interlocking obstruction structure.
  3. Minimal Necessary 4D ToE Specification Sheet (S1..S6).
  4. Quantitative catalog of the 3 remaining logically unclosed escape doors
     (D1, D2, D3) with exact closure thresholds ingested from disk.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from pillar1_master_matrix import CAMPAIGN_BUNDLES, resolve_scratch_mirror

TRACK_DIR = Path(__file__).resolve().parent
RESULTS_DIR = TRACK_DIR / "results"


def build_escape_blueprint(scratch_root: Path) -> dict[str, Any]:
    p1 = json.loads((RESULTS_DIR / "p1_master_16x6_matrix.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "p2_scale_ladder_and_audit.json").read_text(encoding="utf-8"))

    paradigms = p1["paradigms"]
    gates = ("G1", "G2", "G3", "G4", "G5", "G6")

    # 1. Exact pairwise co-pass matrix: count of paradigms with PASS on both Gi and Gj.
    copass: dict[str, dict[str, int]] = {}
    for gi in gates:
        copass[gi] = {}
        for gj in gates:
            copass[gi][gj] = sum(
                1 for row in paradigms if row["gates"][gi] == "PASS" and row["gates"][gj] == "PASS"
            )

    # 2. Even-With-CC-Oracle theorem: count survivors if G5 is hypothetically granted PASS for all 16.
    non_cc_gates = ("G1", "G2", "G3", "G4", "G6")
    cc_oracle_survivors = [
        row["id"] for row in paradigms if all(row["gates"][g] == "PASS" for g in non_cc_gates)
    ]
    min_non_cc_fails = min(
        sum(1 for g in non_cc_gates if row["gates"][g] == "FAIL") for row in paradigms
    )
    min_non_cc_nonpass = min(
        sum(1 for g in non_cc_gates if row["gates"][g] != "PASS") for row in paradigms
    )

    # 3. Load exact live quantitative closure anchors for D1, D2, D3 directly from disk.
    w38c = json.loads(
        (scratch_root / CAMPAIGN_BUNDLES["W38-C"]["dir"] / "results.json").read_text(encoding="utf-8")
    )
    w36c_p3 = json.loads(
        (scratch_root / CAMPAIGN_BUNDLES["W36-C"]["dir"] / "results/pillar3_ads4_cft3_bootstrap.json").read_text(
            encoding="utf-8"
        )
    )
    w34a = json.loads(
        (scratch_root / CAMPAIGN_BUNDLES["W34-A"]["dir"] / "wave34_A_results.json").read_text(
            encoding="utf-8"
        )
    )
    w37a_p3 = json.loads(
        (scratch_root / CAMPAIGN_BUNDLES["W37-A"]["dir"] / "results/p3_results.json").read_text(
            encoding="utf-8"
        )
    )

    # D1 quantitative gaps
    hyp_row_base = w38c["hyperbolic"]["rows"][1]  # reference ell/ell_D = 221.0
    lambda_sp_v7_1_gev = float(hyp_row_base["species_GeV_at_unit_warped_v7"])
    mkk_v7_1_gev = float(hyp_row_base["mkk_GeV_at_unit_warped_v7"])
    lambda_smg_gev = 3.29e15
    d1_species_deficit_dex = math.log10(lambda_smg_gev / lambda_sp_v7_1_gev)
    d1_bbn_ratio = float(w38c["thermal"]["bbn_temperature_ratio"])
    d1_t_vis_mev = float(w38c["thermal"]["axion_gravity_MeV_diagnostic"])
    d1_cc_overshoot_ratio = float(w38c["stability"]["bare_exponential_over_cc_ratio"])
    d1_cc_overshoot_dex = math.log10(d1_cc_overshoot_ratio)

    # D2 quantitative gaps
    eik_first = w36c_p3["n6_higher_spin_universality_test"][
        "planckian_double_trace_eikonal_saturation_2410_21499"
    ][0]
    d2_eikonal_sat_frac = float(eik_first["exact_saturation_fraction"])
    d2_eikonal_gn_s50 = float(eik_first["median_generation_scale_GN_s50"])

    # D3 quantitative gaps
    bd = w34a["pillar3"]["blinov_draper_disjointness_theorem"]
    d3_bd_gap = float(bd["disjoint_gap_4_over_3_minus_n_max"])
    d3_higgs_nmax = float(bd["higgs_naturalness_n_max_with_uv_tail"])
    d3_flrw_dex = float(w37a_p3["flrw_cosmic_history"]["epochs"][-1]["log10_S_over_S_inf"])
    d3_ew_dex = float(
        w37a_p3["flrw_cosmic_history"]["ew_qcd_vacuum_energy_vs_fixed_H"][
            "DeltaV_EW_over_rho_Lambda_dex"
        ]
    )
    d3_qcd_dex = float(
        w37a_p3["flrw_cosmic_history"]["ew_qcd_vacuum_energy_vs_fixed_H"][
            "DeltaV_QCD_over_rho_Lambda_dex"
        ]
    )

    minimal_spec_sheet = [
        {
            "spec_id": "S1",
            "gate": "G1",
            "title": "Ghost-Free 2-Polarization 4D Spin-2 GR with Controlled UV Completion",
            "necessary_condition": (
                "Must propagate exactly 2 massless helicity-+-2 graviton polarizations in the IR "
                "without Stelle spin-2 ghosts (M_2 violating A1c pure-g2 slope -3243/125), "
                "conformal spin-2 dipoles (W31-B2), complex-conjugate IDG poles (W37-B), "
                "projectable c_s^2 < 0 scalar instabilities (W38-B), or discrete flatness/melon breakdown (W38-A)."
            ),
            "audited_pass_count": p1["gate_histogram"]["G1"]["PASS"],
        },
        {
            "spec_id": "S2",
            "gate": "G2",
            "title": "Lorentzian Microcausality, Full 2-to-2 Unitarity & Exact Boost Covariance",
            "necessary_condition": (
                "Must satisfy Lorentzian unitarity, microcausality (no Godel CTCs, no UV superluminal "
                "v_g > c breaching A5, no negative SdS_4 l=0 anti-scrambling shocks violating Cauchy-Schwarz), "
                "and exact boost covariance escaping W34-B's finite-H floor (137/252)*eps + ... >= 50/7 and "
                "W36-B's SO(4,2) trace-cyclicity obstruction."
            ),
            "audited_pass_count": p1["gate_histogram"]["G2"]["PASS"],
        },
        {
            "spec_id": "S3",
            "gate": "G3",
            "title": "Anomaly-Free 48-Weyl (+3 nu_R) Chiral SM with Proton Stability & UV-Safe Yukawa Flow",
            "necessary_condition": (
                "Must generate exactly 48 chiral Weyl fermions (c_Weyl = 73/30, a_Euler = 253/90, "
                "str[a_0] = -68) free of Nielsen-Ninomiya doublers, free of 6D yC=1/3 twistor anomalies, "
                "achieving f_y > 0 (escaping W31-AB's -551G/(640*pi) and W37-B's nonlocal minimal-vertex ceiling), "
                "and maintaining dim-6 proton stability tau(p -> e+ pi0) > 2.4e34 yr (Lambda_SMG > 3.29e15 GeV)."
            ),
            "audited_pass_count": p1["gate_histogram"]["G3"]["PASS"],
        },
        {
            "spec_id": "S4",
            "gate": "G4",
            "title": "Stabilized Moduli Clearing Fifth-Force (38.6 um), BBN (4.1 MeV), GW170817 & Tadpole/Species Ceilings",
            "necessary_condition": (
                "Must either contain zero unstabilized compactification moduli or stabilize every modulus "
                "above Lee 2020 (5.112 meV / 38.6 um), achieve BBN reheating T_RH >= 4.1 MeV, keep "
                "Lambda_sp > Lambda_SMG (3.29e15 GeV), satisfy global tadpole & BDGL/alpha' control, "
                "and clear GW170817 (-3e-15 <= c_T - 1 <= 7e-16) and SME limiting-speed bounds."
            ),
            "audited_pass_count": p1["gate_histogram"]["G4"]["PASS"],
        },
        {
            "spec_id": "S5",
            "gate": "G5",
            "title": "Non-Fine-Tuned Vacuum Energy Control Across str[a_0]=-68, EW (+54.67 dex) & QCD (+43.80 dex)",
            "necessary_condition": (
                "Must stabilize rho_Lambda = 2.518e-47 GeV^4 (+121.54 dex below M_P^4) dynamically across "
                "quartic str[a_0]=-68 vacuum shifts, EW symmetry breaking (+54.67 dex), and QCD confinement "
                "(+43.80 dex), without teleological boundary tuning (|c_hat/c|=1.43e-122), >90% bare Lambda_0 "
                "pre-tuning (2504.15332v1), or Compression-Screening collapse (W34-A)."
            ),
            "audited_pass_count": p1["gate_histogram"]["G5"]["PASS"],
        },
        {
            "spec_id": "S6",
            "gate": "G6",
            "title": "Dynamical FLRW Cosmology Supporting +109.85 dex Horizon Entropy Growth Without Type II_infty Collapse",
            "necessary_condition": (
                "Must accommodate inflationary-to-late-dS horizon entropy growth of +109.85 dex "
                "(log10 S_H: 12.67 -> 122.52) with realistic radiation/matter/acceleration epochs, "
                "without fixed-N inflation crush (-55 to -85 dex), fixed-dim Type II_1 impossibility / "
                "unnormalizable Psi_HH Type II_infty collapse (W37-A), or future-crunch constraints (W31-A)."
            ),
            "audited_pass_count": p1["gate_histogram"]["G6"]["PASS"],
        },
    ]

    escape_doors = [
        {
            "id": "D1",
            "name": "Non-TCS Compact Singular G2 / Chiral Hyperbolic M-Theory",
            "upstream_tracks": ["W37-C", "W38-C"],
            "linked_paradigms": ["P04", "P05"],
            "cleared_gates": ["G1", "G2"],
            "partial_gates": ["G6"],
            "open_or_failed_gates": ["G3", "G4", "G5"],
            "currently_closed_as_survivor": False,
            "quantitative_gaps": {
                "species_scale_at_v7_1_GeV": lambda_sp_v7_1_gev,
                "mkk_at_v7_1_GeV": mkk_v7_1_gev,
                "required_proton_scale_Lambda_SMG_GeV": lambda_smg_gev,
                "species_scale_deficit_dex": round(d1_species_deficit_dex, 4),
                "current_g2_axion_T_vis_MeV": round(d1_t_vis_mev, 6),
                "required_bbn_T_RH_MeV": 4.1,
                "bbn_shortfall_factor": round(d1_bbn_ratio, 3),
                "bare_racetrack_V0_over_rho_Lambda_dex": round(d1_cc_overshoot_dex, 4),
                "lee_2020_floor_meV": 5.112,
                "tcs_obstruction": "Standard TCS fails charged chirality and forces b_3 in [71, 239] or 268-297 moduli (Schoen-dual).",
            },
            "exact_closure_criterion": (
                f"Construct an explicit compact non-TCS singular G2 manifold or chiral hyperbolic H^7/Gamma "
                f"with 48-Weyl SM matter, positive moduli Hessian beyond A~1.28, Lambda_sp > 3.29e15 GeV "
                f"(closing the {d1_species_deficit_dex:.2f} dex species deficit from {lambda_sp_v7_1_gev:.2e} GeV), "
                f"T_RH >= 4.1 MeV (closing the {d1_bbn_ratio:.1f}x BBN shortfall), "
                f"and controlled CC suppressing +{d1_cc_overshoot_dex:.1f} dex bare overshoot across EW/QCD."
            ),
        },
        {
            "id": "D2",
            "name": "Planck-Scale Non-Perturbative 4D QG inside 2410.21499 Eikonal Loophole",
            "upstream_tracks": ["W36-C", "W37-B", "W31-B1", "W32-N6"],
            "linked_paradigms": ["P07", "P14"],
            "cleared_gates": [],
            "partial_gates": ["G1", "G4", "G6"],
            "open_or_failed_gates": ["G2", "G3", "G5"],
            "currently_closed_as_survivor": False,
            "quantitative_gaps": {
                "eikonal_2410_21499_saturation_fraction_beta0p2": d2_eikonal_sat_frac,
                "eikonal_median_scale_GN_s50_beta0p2": round(d2_eikonal_gn_s50, 6),
                "sm48_c_weyl_exact": "73/30",
                "local_fR_fy_ceiling": "-551*G/(640*pi)",
                "nonlocal_minimal_vertex_fy_sign": "STRICTLY_NEGATIVE",
                "open_link1_blocker": "L1-OPEN-03 (4D graviton 1/t IR log & finite-resolution scattering map)",
                "ew_qcd_cc_dex": [round(d3_ew_dex, 2), round(d3_qcd_dex, 2)],
            },
            "exact_closure_criterion": (
                "Construct a non-perturbative Planck-scale 4D Lorentzian graviton+SM48 S-matrix inside "
                "2410.21499's double-trace eikonal loophole proving full 2-to-2 unitarity without complex "
                "ghost poles or AdS_4->dS_4 Shapiro inversion, resolving L1-OPEN-03, achieving f_y > 0 via "
                "non-minimal/strongly coupled matter-gravity vertices, and controlling str[a_0]=-68 and EW/QCD CC."
            ),
        },
        {
            "id": "D3",
            "name": "Non-Autonomous Cosmological Vacuum Dynamics",
            "upstream_tracks": ["W34-A", "W37-A", "W33-A"],
            "linked_paradigms": ["P11", "P14"],
            "cleared_gates": [],
            "partial_gates": ["G1", "G2"],
            "open_or_failed_gates": ["G3", "G4", "G5", "G6"],
            "currently_closed_as_survivor": False,
            "quantitative_gaps": {
                "blinov_draper_cc_lower_bound": "4/3",
                "blinov_draper_higgs_n_max_uv_tail": round(d3_higgs_nmax, 6),
                "blinov_draper_disjoint_gap": round(d3_bd_gap, 6),
                "bare_lambda0_pretuning_floor_pct": 90.0,
                "flrw_horizon_entropy_growth_dex": round(d3_flrw_dex, 4),
                "ew_transition_dex": round(d3_ew_dex, 4),
                "qcd_transition_dex": round(d3_qcd_dex, 4),
                "sds4_l0_shock_sign": "STRICTLY_NEGATIVE",
                "static_patch_algebra_collapse": "Type II_1 impossible -> unnormalizable Psi_HH Type II_infty",
            },
            "exact_closure_criterion": (
                "Formulate non-autonomous (explicitly dynamical/non-equilibrium) cosmological vacuum dynamics "
                "that simultaneously escapes W34-A's Compression-Screening Tradeoff (eta_RG <= 1 collapse), "
                "Blinov-Draper's 0.3083 CC-vs-Higgs disjointness, and >90% bare Lambda_0 pre-tuning, while "
                "also escaping W37-A's SdS_4 l=0 negative-shock Cauchy-Schwarz breach and accommodating "
                "+109.85 dex FLRW horizon entropy growth without Type II_infty collapse."
            ),
        },
    ]

    result = {
        "schema_version": "w39c-pillar3-v1",
        "track": "W39-C",
        "pillar": "P3_minimal_escape_blueprint_and_three_doors",
        "master_zero_survivor_summary": {
            "total_paradigms": len(paradigms),
            "joint_6gate_survivors": p1["survivor_count"],
            "even_with_idealized_cc_oracle_survivors": len(cc_oracle_survivors),
            "cc_oracle_survivor_ids": cc_oracle_survivors,
            "min_hard_fails_all_6_gates": p1["min_hard_fails_per_paradigm"],
            "min_hard_fails_excluding_G5": min_non_cc_fails,
            "min_nonpass_gates_excluding_G5": min_non_cc_nonpass,
            "gates_with_zero_passes": [
                g for g in gates if p1["gate_histogram"][g]["PASS"] == 0
            ],
            "gates_with_universal_fail": [
                g for g in gates if p1["gate_histogram"][g]["FAIL"] == len(paradigms)
            ],
        },
        "pairwise_gate_copass_matrix": copass,
        "minimal_4d_toe_specification_sheet": minimal_spec_sheet,
        "escape_doors_count": len(escape_doors),
        "escape_doors": escape_doors,
        "p3_escape_blueprint_and_3_doors_formalized": True,
        "cross_ref_lean_waves31_38_theorems": p2["cross_wave_lean_audit"][
            "wave31_38_reported_verified_theorems_sum"
        ],
    }
    return result


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    scratch_root = resolve_scratch_mirror()
    result = build_escape_blueprint(scratch_root)
    out_path = RESULTS_DIR / "p3_escape_blueprint.json"
    out_path.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    ms = result["master_zero_survivor_summary"]
    print(
        f"Pillar 3 complete: joint_survivors={ms['joint_6gate_survivors']}/16, "
        f"even_with_CC_oracle={ms['even_with_idealized_cc_oracle_survivors']}/16, "
        f"zero_pass_gates={ms['gates_with_zero_passes']}, "
        f"universal_fail_gates={ms['gates_with_universal_fail']}, "
        f"doors={result['escape_doors_count']}"
    )


if __name__ == "__main__":
    main()
