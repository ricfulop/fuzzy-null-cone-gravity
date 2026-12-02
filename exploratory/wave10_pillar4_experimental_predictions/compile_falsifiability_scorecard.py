#!/usr/bin/env python3
"""Compile Master 5-Channel Experimental Predictions & Falsifiability Scorecard.

Executes or refreshes Channels 1, 2, 3, 4, and 5 from first principles and emits:
  - channel1_results.json
  - channel2_results.json
  - channel345_results.json
  - falsifiability_scorecard.json  (ranked by Testability Tier: Tier A -> Tier B -> Tier C)
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Dict, List

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import channel1_interferometry_gquest as ch1
import channel2_dark_energy_nonphantom as ch2
import channel345_gw_cmb_sm_bounds as ch345
import common_pillar4 as cp


TIER_ORDER = {
    cp.TestabilityTier.TIER_A.value: 0,
    cp.TestabilityTier.TIER_B.value: 1,
    cp.TestabilityTier.TIER_C.value: 2,
}


def compile_scorecard() -> Dict[str, Any]:
    """Run all five channels and assemble the ranked falsifiability scorecard."""
    r1 = ch1.run_channel1_analysis()
    r2 = ch2.run_channel2_analysis()
    r345 = ch345.run_channels_345_analysis()
    r3 = r345["channel3"]
    r4 = r345["channel4"]
    r5 = r345["channel5"]

    cp.save_json_strict(cp.PILLAR4_DIR / "channel1_results.json", r1)
    cp.save_json_strict(cp.PILLAR4_DIR / "channel2_results.json", r2)
    cp.save_json_strict(cp.PILLAR4_DIR / "channel345_results.json", r345)

    dr2_desy5 = next(row for row in r2["desi_constraints"] if row["label"] == "DESI DR2 + CMB + DESY5")
    dr2_panth = next(row for row in r2["desi_constraints"] if row["label"] == "DESI DR2 + CMB + Pantheon+")
    dr2_union = next(row for row in r2["desi_constraints"] if row["label"] == "DESI DR2 + CMB + Union3")

    gquest = next(d for d in r1["detectors"] if "GQuEST" in d["name"])
    holo = next(d for d in r1["detectors"] if "Holometer" in d["name"])
    ligo = next(d for d in r1["detectors"] if "LIGO" in d["name"])

    bk18 = r3["experiments"][0]
    cmbs4 = r3["experiments"][1]

    echo_10 = r4["echo_sweep_delta_l_Pl"][0]
    echo_1e6 = r4["echo_sweep_delta_l_Pl"][4]
    c4r = r4["dimensionless_area_vs_qnm_ratios"]

    c5m = r5["magnetar_birefringence_ixpe"]
    c5upc_lhc = r5["upc_light_by_light"][0]
    c5ps = r5["pati_salam_rg_and_proton_decay"]

    entries: List[Dict[str, Any]] = [
        {
            "id": "Ch2_DarkEnergy_NonPhantom_CPL",
            "channel": "Channel 2: Dark Energy CPL Non-Phantom GSL",
            "observable": "w_eff(z) >= -1 across z in [0, 3] (w0 >= -1, w0 + 0.75 wa >= -1)",
            "tier": cp.TestabilityTier.TIER_A.value,
            "theoretical_anchor": "Bridge A (S_dS = 3 pi / (Lambda G hbar)) + Wave 7 smooth covariance GSL",
            "prediction_si_and_natural": {
                "LCDM_vertex": [-1.0, 0.0],
                "k_dS_obs": cp.K_DS_OBS,
                "S_dS_obs_nats": cp.S_DS_OBS_NATS,
                "CPL_allowed_boundary": "w0 >= -1 and w0 + 0.75 * wa >= -1 (z<=3); w0 + wa >= -1 (all a in [0,1])",
            },
            "experimental_comparison": {
                "DESI_DR2_PantheonPlus_tension_sigma": [
                    dr2_panth["tensions_sigma_below_nonphantom"]["z3_rho_0"],
                    dr2_panth["tensions_sigma_below_nonphantom"]["z3_rho_m0p88"],
                ],
                "DESI_DR2_DESY5_tension_sigma": [
                    dr2_desy5["tensions_sigma_below_nonphantom"]["z3_rho_0"],
                    dr2_desy5["tensions_sigma_below_nonphantom"]["z3_rho_m0p88"],
                ],
                "DESI_DR2_Union3_tension_sigma": [
                    dr2_union["tensions_sigma_below_nonphantom"]["z3_rho_0"],
                    dr2_union["tensions_sigma_below_nonphantom"]["z3_rho_m0p88"],
                ],
                "Euclid_Roman_projected_sigma_at_DESY5_fid": r2["stage4_forecasts"][1]["projected_sigma_rejection_z0_to_3"],
                "required_Delta_S_bulk_loophole_nats": dr2_desy5["bulk_loophole_budget"]["required_Delta_S_bulk_min_nats"],
            },
            "status_verdict": (
                "Pure-DE non-phantom GSL sits in 2.3-3.5 sigma tension with DESI DR2+CMB+DESY5 "
                "(unless compensated by Delta S_bulk >= 3.11e122 nats, 1e18x SMBH entropy); "
                "total FLRW apparent-horizon S_AH still grows (w_tot_min = -0.526 > -1). "
                "Decisively tested by Euclid/Roman."
            ),
        },
        {
            "id": "Ch1_Interferometry_GQuEST_Holometer_LIGO",
            "channel": "Channel 1: Quantum-Diamond Interferometry (GQuEST / Holometer / LIGO)",
            "observable": "Modular variance alpha_eff(k_cl) -> strain PSD S_h(f) and delta L_rms / L",
            "tier": cp.TestabilityTier.TIER_B.value,
            "theoretical_anchor": "Moonshot 3 smooth-Gamma Type II_1 clock + Verlinde-Zurek / Banks-Zurek causal diamond",
            "prediction_si_and_natural": {
                "alpha_eff_k36_L5m": gquest["alpha_eff_k36"],
                "clock_shift_over_S_diamond": gquest["clock_shift_k36_over_S_diamond"],
                "GQuEST_sqrt_Sh_pk_inv_rtHz": gquest["si_at_alpha_1"]["sqrt_S_h_pk_per_sqrtHz"],
                "GQuEST_sqrt_SL_pk_m_rtHz": gquest["si_at_alpha_1"]["sqrt_S_L_pk_m_per_sqrtHz"],
                "GQuEST_rms_strain": gquest["si_at_alpha_1"]["rms_strain_deltaL_over_L"],
                "Holometer_sqrt_SL_pk_m_rtHz": holo["si_at_alpha_1"]["sqrt_S_L_pk_m_per_sqrtHz"],
                "LIGO_sqrt_SL_pk_m_rtHz": ligo["si_at_alpha_1"]["sqrt_S_L_pk_m_per_sqrtHz"],
            },
            "experimental_comparison": {
                "Holometer_alpha_limits_IR_noIR": [
                    holo["alpha_limit_with_ir_cutoff"],
                    holo["alpha_limit_no_ir_cutoff"],
                ],
                "LIGO_alpha_limits_IR_noIR": [
                    ligo["alpha_limit_with_ir_cutoff"],
                    ligo["alpha_limit_no_ir_cutoff"],
                ],
                "GQuEST_discovery_band_alpha": gquest["discovery_band_alpha"],
            },
            "status_verdict": (
                "Fixed k_cl = O(1) keeps alpha_eff = 1.000000 (+O(1e-70)). Conditionally Tier A at GQuEST "
                "(10-30 MHz, alpha in [0.1, 0.6]) ONLY under VZ/BZ collective sqrt(l_P L) IR accumulation; "
                "local non-enhanced fluctuations (l_P/L ~ 3.2e-36) drop to Tier C."
            ),
        },
        {
            "id": "Ch4a_BH_Ringdown_Echoes_And_Area_Gap",
            "channel": "Channel 4a: BH Ringdown Echoes & U_q(sl_2)_k Area Spectrum",
            "observable": "Echo delay Delta t_echo, f_echo, and area-gap transition omega_min / kappa_H",
            "tier": cp.TestabilityTier.TIER_B.value,
            "theoretical_anchor": "Moonshot 3 / Paper II U_q(sl_2)_k corner area gap (gamma_inf = 0.274067)",
            "prediction_si_and_natural": {
                "omega_singlet_over_kappa_H": c4r["omega_min_singlet_2xhalf_over_kappa_H"],
                "omega_single_half_over_kappa_H": c4r["omega_min_single_half_over_kappa_H"],
                "omega_j1_over_kappa_H": c4r["omega_j1_over_kappa_H"],
                "omega_220_over_kappa_H_exact": c4r["leaver_omega_220_over_kappa_H_exact"],
                "ratio_singlet_over_omega220_exact": c4r["ratio_singlet_over_exact_omega220_kappaH"],
                "ratio_singlet_over_Rs_omega220_2M_conv": c4r["ratio_singlet_over_Rs_omega220_2M_convention"],
                "echo_10Msun_dt_ms": echo_10["delta_t_echo_ms"],
                "echo_10Msun_f_Hz": echo_10["f_echo_Hz"],
                "echo_1e6Msun_dt_s": echo_1e6["delta_t_echo_s"],
                "echo_1e6Msun_f_Hz": echo_1e6["f_echo_Hz"],
            },
            "experimental_comparison": {
                "LIGO_ET_10Msun_echo_Hz": echo_10["f_echo_Hz"],
                "LISA_1e6Msun_echo_Hz": echo_1e6["f_echo_Hz"],
                "macroscopic_N_punc_10Msun": echo_10["N_punc_upper_bound"],
            },
            "status_verdict": (
                f"Frequencies sit inside LIGO/ET ({echo_10['f_echo_Hz']:.1f} Hz at 10 M_sun) and "
                f"LISA ({echo_1e6['f_echo_Hz']*1e3:.3f} mHz at 1e6 M_sun) bands, "
                "but observability requires nonzero horizon reflectivity despite BH absorption and avoidance of "
                f"N_punc ~ {echo_10['N_punc_upper_bound']:.2e} thermal/combinatorial line broadening."
            ),
        },
        {
            "id": "Ch5b_PatiSalam_Unification_And_Proton_Decay",
            "channel": "Channel 5b: Bridge D Pati-Salam Unification & Proton Lifetime",
            "observable": "1-loop Pati-Salam matching scale M_PS and SO(10) dim-6 tau_p(p -> e+ pi0)",
            "tier": cp.TestabilityTier.TIER_B.value,
            "theoretical_anchor": "Bridge D 6D Ginsparg-Wilson U(4)_PS x U(2)_L x U(2)_R branes + Bridge B M_new",
            "prediction_si_and_natural": {
                "M_PS_1loop_LR_GeV": c5ps["M_PS_1loop_LR_GeV"],
                "M_23_alpha2_eq_alpha3_GeV": c5ps["M_23_alpha2_eq_alpha3_GeV"],
                "BridgeB_M_new_range_GeV": [cp.BRIDGE_B_MNEW_MIN_GEV, cp.BRIDGE_B_MNEW_MAX_GEV],
                "tau_p_at_M_GUT_2e16_yr": c5ps["proton_decay_benchmarks"][2]["tau_p_yr"],
                "tau_p_at_M_new_min_yr": c5ps["proton_decay_benchmarks"][3]["tau_p_yr"],
            },
            "experimental_comparison": {
                "SuperK_tau_p_lower_bound_yr": 2.4e34,
                "HyperK_tau_p_reach_yr": 1.0e35,
                "KL_mue_flavor_lower_bound_GeV": 1.0e6,
            },
            "status_verdict": (
                "Pure SU(4)_C x SU(2)_L x SU(2)_R conserves B at dim-6 via gauge bosons (tau_p -> inf, "
                "7 orders above K_L -> mu e bound). Hyper-K (1e35 yr) probes SO(10)-embedded X,Y scale ~1e16 GeV; "
                "Bridge B's M_new >= 7.68e17 GeV sits >= 38.4x above M_GUT."
            ),
        },
        {
            "id": "Ch3_CMB_Primordial_GW_UV_EFT",
            "channel": "Channel 3: CMB Primordial Tensors (R^3 Null Parity & R^4 Suppression)",
            "observable": "Tree R^3 parity violation (a_3 = 0) and R^4 shift (H_inf / M_new)^6",
            "tier": cp.TestabilityTier.TIER_C.value,
            "theoretical_anchor": "Bridge B SM species scale (7.68e17..1.80e18 GeV) + Wave 8/9 Wall 1 (a_3 = 0)",
            "prediction_si_and_natural": {
                "a3_tree_R3": 0.0,
                "H_inf_BK18_max_GeV": bk18["H_inf_GeV"],
                "H_inf_CMBS4_target_GeV": cmbs4["H_inf_GeV"],
                "R4_suppression_BK18_max": bk18["R4_dim8_suppression_at_Mnew_min_(H_over_Mnew)^6"],
                "R4_suppression_CMBS4": cmbs4["R4_dim8_suppression_at_Mnew_min_(H_over_Mnew)^6"],
            },
            "experimental_comparison": {
                "BICEP_Keck_BK18_r_limit": 0.036,
                "CMBS4_LiteBIRD_r_target": 1.0e-3,
                "M_new_min_over_H_inf_BK18": bk18["ratio_Mnew_min_over_H_inf"],
            },
            "status_verdict": (
                "Exact null prediction of zero tree-level R^3 primordial tensor parity violation (a_3 = 0). "
                "Surviving R^4 EFT shifts scale as (H_inf/M_new)^6 <= 5.28e-26 (Tier C unobservable)."
            ),
        },
        {
            "id": "Ch4b_BH_Tidal_Love_Numbers_R4",
            "channel": "Channel 4b: Black Hole Static Tidal Love Numbers (Wall 1 R^4)",
            "observable": "k_2^{Love} EFT shift ~ g_0 (M_new R_s / hbar c)^-6",
            "tier": cp.TestabilityTier.TIER_C.value,
            "theoretical_anchor": "Wave 8/9 Wall 1 (a_3 = 0 kills R^3) + Bridge B M_new",
            "prediction_si_and_natural": {
                "M_new_min_times_R_s_10Msun": echo_10["M_new_min_times_R_s_dimless"],
                "k2_Love_R4_10Msun_max": echo_10["tidal_love_k2_R4_max"],
                "k2_Love_hypothetical_R3_10Msun": echo_10["tidal_love_hypothetical_R3_scaling_ref"],
            },
            "experimental_comparison": {
                "LIGO_ET_k2_precision": "~1e-2 to 1e-4",
            },
            "status_verdict": (
                "Zero R^3 (a_3 = 0) pushes leading Love correction to R^4 ~ (M_new R_s)^-6 <= 1.04e-228 "
                "at 10 M_sun (even hypothetical R^3 is ~1e-153). Strictly Tier C unobservable."
            ),
        },
        {
            "id": "Ch5a_Photon_Graviton_IXPE_And_UPC",
            "channel": "Channel 5a: Photon-Graviton c_{RF^2} (IXPE Magnetar & LHC/FCC UPC)",
            "observable": "Vacuum birefringence Delta n_{RF^2} / Delta n_QED and 4-gamma UPC EFT shift",
            "tier": cp.TestabilityTier.TIER_C.value,
            "theoretical_anchor": "Bridge B coupled (hh, h gamma, gamma gamma) SDP (|c_{RF^2}| <= 7.97, M_new >= 7.68e17 GeV)",
            "prediction_si_and_natural": {
                "c_RF2_abs_max_BridgeB": c5m["c_RF2_max_bridgeB_k1e4"],
                "delta_n_RF2_max": c5m["delta_n_RF2_max_at_Mnew_min"],
                "delta_n_QED_surface": c5m["delta_n_QED_surface"],
                "ratio_dn_RF2_over_QED": c5m["ratio_delta_n_RF2_over_QED"],
                "LHC_UPC_dim8_amp_ratio": c5upc_lhc["rel_shift_dim8_EFT_over_QED"],
                "LHC_UPC_pure_EFT_xs_ratio": c5upc_lhc["pure_EFT_cross_section_ratio"],
            },
            "experimental_comparison": {
                "IXPE_4U_0142_61_QED_birefringence": c5m["delta_n_QED_surface"],
                "ATLAS_CMS_UPC_QED_fiducial_nb": "78-120 nb (SM QED confirmed)",
            },
            "status_verdict": (
                "Gravitational Weyl-Maxwell birefringence is ~2.4e-72 of QED and LHC/FCC UPC amplitude shifts "
                "are ~1.6e-64..4.0e-63. Strictly Tier C unobservable."
            ),
        },
    ]

    entries.sort(key=lambda e: TIER_ORDER[e["tier"]])

    tier_counts = {
        cp.TestabilityTier.TIER_A.value: sum(1 for e in entries if e["tier"] == cp.TestabilityTier.TIER_A.value),
        cp.TestabilityTier.TIER_B.value: sum(1 for e in entries if e["tier"] == cp.TestabilityTier.TIER_B.value),
        cp.TestabilityTier.TIER_C.value: sum(1 for e in entries if e["tier"] == cp.TestabilityTier.TIER_C.value),
    }

    scorecard = {
        "campaign": "Wave 10 Pillar 4: 5-Channel Experimental Predictions & Falsifiability Dossier",
        "tier_definitions": cp.TIER_DEFINITIONS,
        "tier_counts": tier_counts,
        "ranked_observables": entries,
        "global_honesty_summary": {
            "tier_a_count": tier_counts[cp.TestabilityTier.TIER_A.value],
            "tier_b_count": tier_counts[cp.TestabilityTier.TIER_B.value],
            "tier_c_count": tier_counts[cp.TestabilityTier.TIER_C.value],
            "key_takeaway": (
                "Only Channel 2 (non-phantom dark energy w_eff(z) >= -1) is currently directly constrained "
                "at the 2.3-3.5 sigma level by DESI DR2+CMB+SNe (modulo the O(10^122)-nat bulk loophole and "
                "matter-dominated apparent horizon growth). Channels 1, 4a, and 5b sit in Tier B depending "
                "on VZ/BZ IR accumulation (GQuEST), horizon reflectivity & line coherence (echoes), or SO(10) "
                "embedding near 1e16 GeV (Hyper-K). Channels 3, 4b, and 5a are strictly Planck-buried Tier C."
            ),
        },
    }
    cp.save_json_strict(cp.PILLAR4_DIR / "falsifiability_scorecard.json", scorecard)
    return scorecard


def main() -> None:
    sc = compile_scorecard()
    cp.append_decision(
        phase="scorecard",
        decision="Compiled master falsifiability_scorecard.json across all 5 channels (Tier A/B/C ranked)",
        why="Provide a single strictly verified, zero-NaN falsifiability ranking separating near-term tests from Tier C effects",
        evidence="compile_falsifiability_scorecard.py -> falsifiability_scorecard.json",
        result=f"tiers A/B/C = {sc['tier_counts']['Tier A']}/{sc['tier_counts']['Tier B']}/{sc['tier_counts']['Tier C']}",
    )
    print("Compiled falsifiability_scorecard.json:")
    for item in sc["ranked_observables"]:
        print(f"  [{item['tier']}] {item['id']} -> {item['observable']}")


if __name__ == "__main__":
    main()
