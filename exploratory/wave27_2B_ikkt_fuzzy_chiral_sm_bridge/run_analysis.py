"""Master exact finite-matrix analysis runner for Wave 27 Track W27-2B.

Executes all exact Dirac, gauge/anomaly/hypercharge, Yukawa, and bosonic
fluctuation Hessian computations across all three canonical 10D IKKT internal
fuzzy SM families, evaluates the frozen Task-0 gate (verdict.py), and writes
strict RFC-8259 results.json.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List

from bosonic_hessian import (
    analyze_abn_csz_ant_bosonic_stability,
    analyze_szs_bosonic_stability,
)
from dirac_and_gauge import (
    analyze_ant_dirac_spectrum,
    analyze_csz_dirac_spectrum,
    analyze_gauge_anomalies_and_hypercharge,
    analyze_szs_dirac_and_mirror_scaling,
)
from verdict import evaluate_track, load_gate

HERE = Path(__file__).resolve().parent


def build_candidate_evaluations(
    csz_dirac: Dict[str, Any],
    ant_dirac: Dict[str, Any],
    szs_dirac: Dict[str, Any],
    gauge_data: Dict[str, Any],
    abn_csz_ant_bos: Dict[str, Any],
    szs_bos: Dict[str, Any],
) -> List[Dict[str, Any]]:
    """Assemble exact measured metrics for all three candidate families from raw results."""
    anoms = gauge_data["anomalies"]
    max_sm_anom = max(
        abs(anoms["Y"]["A_SU3sq_U1_3gen"]),
        abs(anoms["Y"]["A_SU2sq_U1_3gen"]),
        abs(anoms["Y"]["A_U1cubed_3gen"]),
        abs(anoms["Y"]["A_gravsq_U1_3gen"]),
    )

    # Family 1: CSZ/ABN intersecting fuzzy spheres (1107.0265, 0712.0646)
    csz_perp = abn_csz_ant_bos["csz_perpendicular_s2_456_678"]
    csz_flux3 = abn_csz_ant_bos["csz_flux3_tangent_s2"]
    csz_min_hess = min(
        min(r["min_eig_phys"] for r in csz_perp),
        min(r["min_eig_phys"] for r in csz_flux3),
    )
    csz_eom_cs = max(r["eom_rel_residual"] for r in csz_perp)
    csz_eom_pure = min(r["pure_ikkt_check"]["normalized_eom_residual"] for r in csz_perp)
    csz_cand = {
        "id": "csz_abn_intersecting_fuzzy_spheres",
        "generations": 3,
        "exact_chiral_index": csz_dirac["cutoff_table"][-1]["exact_chiral_index"],
        "kk_gap": csz_dirac["cutoff_table"][-1]["smallest_4_abs_pairs"][-1],
        "light_mode_max": 0.0,
        "mirror_present": True,
        "mirror_mass_over_mw": 1.0,
        "uses_offshell_warp_factor": False,
        "contains_sm_gauge_group": True,
        "exotic_chiral_states": 0,
        "max_abs_sm_anomaly": max_sm_anom,
        "k_Y": gauge_data["hypercharge_kY_table"]["csz_4brane_equal_vol"]["k_Y"],
        "g3_sq_over_g2_sq": 1.0,
        "thooft_coupling": None,
        "all_extra_u1_mass_derived": False,
        "has_ew_higgs_doublet": True,
        "yukawa_rank_up": 0,
        "yukawa_rank_down": 3,
        "yukawa_rank_lepton": 3,
        "higgs_vev_preserves_chirality": True,
        "eom_residual_pure_ikkt": csz_eom_pure,
        "eom_residual_claimed_potential": csz_eom_cs,
        "min_bosonic_hessian_eig": csz_min_hess,
        "nonlinear_collapse_delta_v": None,
        "requires_link2_breaking_soft_susy_tuning": False,
        "fabricated_proxy_spectrum_used": False,
        "num_cutoffs_diagonalized": len(csz_perp),
    }

    # Family 2: ANT 5-stack squashed S^2 cap (S^2 x S^2) 3-gen SM (1305.5547, 1401.7848)
    ant_last = ant_dirac["cutoff_table"][-1]
    ant_bos_rows = abn_csz_ant_bos["ant_squashed_3gen_stability"]
    ant_k5_ky = [r for r in gauge_data["hypercharge_kY_table"]["ant_5stack_by_k"] if r["k"] == 5][0]
    ant_yuk_rank = ant_dirac["yukawa_overlap_k5"]["rank"]
    ant_cand = {
        "id": "ant_squashed_s2_x_s2_3gen",
        "generations": 3,
        "exact_chiral_index": ant_last["exact_chiral_index"],
        "kk_gap": ant_last["lambda_4_kk"],
        "light_mode_max": ant_last["lambda_3"],
        "mirror_present": True,
        "mirror_mass_over_mw": ant_last["mirror_to_sm_ratio_M_eq_I"],
        "uses_offshell_warp_factor": True,
        "contains_sm_gauge_group": True,
        "exotic_chiral_states": 0,
        "max_abs_sm_anomaly": max_sm_anom,
        "k_Y": ant_k5_ky["k_Y"],
        "g3_sq_over_g2_sq": ant_k5_ky["g3_sq_over_g2_sq"],
        "thooft_coupling": None,
        "all_extra_u1_mass_derived": False,
        "has_ew_higgs_doublet": True,
        "yukawa_rank_up": ant_yuk_rank,
        "yukawa_rank_down": ant_yuk_rank,
        "yukawa_rank_lepton": ant_yuk_rank,
        "higgs_vev_preserves_chirality": True,
        "eom_residual_pure_ikkt": ant_bos_rows[-1]["pure_ikkt_normalized_res"],
        "eom_residual_claimed_potential": ant_bos_rows[-1]["cs_deformed_rel_res"],
        "min_bosonic_hessian_eig": min(r["cs_offdiag_min_phys"] for r in ant_bos_rows),
        "nonlinear_collapse_delta_v": None,
        "requires_link2_breaking_soft_susy_tuning": False,
        "fabricated_proxy_spectrum_used": False,
        "num_cutoffs_diagonalized": len(ant_dirac["cutoff_table"]),
    }

    # Family 3: SZS squashed SU(3) coadjoint orbits C_N[mu] + Higgs (1409.1440, 1504.05703, 1803.07323)
    szs_min_row = szs_dirac["mirror_to_mW_scaling"][0]
    c11_m0 = szs_bos["c11_chiral_higgs_M_sweep"][0]
    pure_cp2_n1 = szs_bos["pure_cp2_stability"][0]
    szs_offshell = szs_bos["steinacker_1504_mirror_higgs_offshell"]
    szs_cand = {
        "id": "szs_squashed_su3_orbits_and_higgs",
        "generations": 3,
        "exact_chiral_index": szs_dirac["pure_cp2_table"][0]["exact_chiral_index"],
        "kk_gap": szs_dirac["steinacker_1504_minimal"]["kk_gap"],
        "light_mode_max": 0.0,
        "mirror_present": True,
        "mirror_mass_over_mw": szs_min_row["ratio_min_over_mW"],
        "uses_offshell_warp_factor": False,
        "contains_sm_gauge_group": True,
        "exotic_chiral_states": 2,  # e' and u' in 1504.05703 Eq. (5.1) & 1803.07323 Eq. (6.6)
        "max_abs_sm_anomaly": max_sm_anom,
        "k_Y": szs_min_row["k_Y"],
        "g3_sq_over_g2_sq": szs_min_row["g3_sq_over_g2_sq"],
        "thooft_coupling": szs_min_row["thooft_lambda_at_g2_0652"],
        "all_extra_u1_mass_derived": False,
        "has_ew_higgs_doublet": True,
        "yukawa_rank_up": szs_dirac["steinacker_1504_minimal"]["yukawa_rank"],
        "yukawa_rank_down": szs_dirac["steinacker_1504_minimal"]["yukawa_rank"],
        "yukawa_rank_lepton": szs_dirac["steinacker_1504_minimal"]["yukawa_rank"],
        "higgs_vev_preserves_chirality": False,  # On-shell G_2 Higgs collapses chirality; chiral mirror Higgs is off-shell
        "eom_residual_pure_ikkt": pure_cp2_n1["pure_ikkt_normalized_res"],
        "eom_residual_claimed_potential": szs_offshell["normalized_eom_res_M0"],
        "min_bosonic_hessian_eig": c11_m0["min_eig_gf"],
        "nonlinear_collapse_delta_v": pure_cp2_n1["nonlinear_collapse_delta_V"],
        "requires_link2_breaking_soft_susy_tuning": True,
        "fabricated_proxy_spectrum_used": False,
        "num_cutoffs_diagonalized": len(szs_dirac["pure_cp2_table"]),
    }

    return [csz_cand, ant_cand, szs_cand]


def run_all(write_json: bool = True) -> Dict[str, Any]:
    """Execute full W27-2B numerical suite and return complete results payload."""
    gate = load_gate()
    csz_dirac = analyze_csz_dirac_spectrum()
    ant_dirac = analyze_ant_dirac_spectrum()
    szs_dirac = analyze_szs_dirac_and_mirror_scaling()
    gauge_data = analyze_gauge_anomalies_and_hypercharge()
    abn_csz_ant_bos = analyze_abn_csz_ant_bosonic_stability()
    szs_bos = analyze_szs_bosonic_stability()

    candidates = build_candidate_evaluations(
        csz_dirac=csz_dirac,
        ant_dirac=ant_dirac,
        szs_dirac=szs_dirac,
        gauge_data=gauge_data,
        abn_csz_ant_bos=abn_csz_ant_bos,
        szs_bos=szs_bos,
    )
    verdict_payload = evaluate_track(
        candidates, gate=gate, fabricated_proxy_spectrum_used=False
    )

    payload: Dict[str, Any] = {
        "track_id": gate["track_id"],
        "fabricated_proxy_spectrum_used": False,
        "verdict_evaluation": verdict_payload,
        "candidate_metrics": candidates,
        "csz_dirac": csz_dirac,
        "ant_dirac": ant_dirac,
        "szs_dirac": szs_dirac,
        "gauge_anomalies_hypercharge": gauge_data,
        "abn_csz_ant_bosonic": abn_csz_ant_bos,
        "szs_bosonic": szs_bos,
    }
    if write_json:
        out_path = HERE / "results.json"
        out_path.write_text(
            json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    return payload


if __name__ == "__main__":
    result = run_all(write_json=True)
    ve = result["verdict_evaluation"]
    print(f"VERDICT: {ve['verdict']}")
    for ev in ve["candidate_evaluations"]:
        print(f"  {ev['id']}: {ev['grades']} (obstructed={ev['obstructed_tachyon_or_mirrors']})")
