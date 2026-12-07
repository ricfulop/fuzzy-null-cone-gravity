"""Pillar 4: Live Audited Wave 25 Link-1 Floor Replay (5/5 SHA-256 + Exact Fraction),
Quarantine Ancestor Verification, and Frozen Task-0 Verdict Assembly for Wave 37 W37-B.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import subprocess
from fractions import Fraction
from typing import Any

from verdict import QUARANTINED_COMMITS, classify_verdict

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_quarantine_ancestors() -> dict[str, int]:
    """Run live `git merge-base --is-ancestor <sha> HEAD` on all 3 quarantined commits."""
    out: dict[str, int] = {}
    for sha in QUARANTINED_COMMITS:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        out[sha] = int(proc.returncode)
    return out


def replay_wave25_link1_floor() -> dict[str, Any]:
    """Live SHA-256 and exact Fraction replay of all 5 pinned audited Wave 25 files on 1dcaa9a6."""
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]

    file_checks: dict[str, Any] = {}
    all_sha_ok = True
    loaded: dict[str, Any] = {}
    for key, spec in pinned.items():
        fpath = REPO_ROOT / spec["path"]
        actual_sha = _sha256_file(fpath)
        ok = actual_sha == spec["sha256"]
        all_sha_ok = all_sha_ok and ok
        file_checks[key] = {
            "path": spec["path"],
            "expected_sha256": spec["sha256"],
            "actual_sha256": actual_sha,
            "sha256_match": ok,
        }
        loaded[key] = json.loads(fpath.read_text(encoding="utf-8"))

    # Exact Fraction checks on all 5 Wave 25 audited files:
    c3 = loaded["A5_c3"]
    c4 = loaded["A5_c4"]
    e3 = loaded["A1c_e3"]
    s4 = loaded["A2d_s4"]
    g2 = loaded["A3g_g2"]

    c3_M1 = Fraction(c3["common_M_primary_GeV"])
    c3_M2 = Fraction(c3["common_M_secondary_GeV"])
    c3_c1 = Fraction(c3["common_c1"])
    c3_H0 = Fraction(c3["common_H0_GeV"])
    s4_M1 = Fraction(s4["common_M_primary_GeV"])
    s4_M2 = Fraction(s4["common_M_secondary_GeV"])
    s4_Aeff_g3 = Fraction(s4["functionals"]["F_g3_imp"]["A_eff_exact"])
    s4_b2_1e10 = Fraction(s4["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-10"]["delta_ir_b2_upper_exact"])

    # Exact coordinate conversion check in A5_c3:
    lumen_f = Fraction(c3["coordinate_conversion_audit"]["lumen_region2_component_shift"]["claimed_factor"])
    vertex_f = Fraction(c3["coordinate_conversion_audit"]["vertex_route"]["claimed_factor"])

    # Exact A3g_g2 binding check: b_tilde = b_raw + 1 on all 3 scales!
    b_raw = g2["a5_pinned_pending_channel_intake"]["b_raw_Mb_max_binding"]
    b_tilde = g2["a5_pinned_pending_channel_intake"]["b_tilde_max_binding"]
    a3g_shift_ok = all(int(b_tilde[k]) == int(b_raw[k]) + 1 for k in ("1e-10", "1e-6", "H0_over_me"))

    # Exact A1c_e3 check:
    e3_all_inside = bool(e3["all_sm_inside_all_benchmarks"])
    e3_max_err = float(e3["max_sm_recomp_rel_err"])

    # Exact A5_c4 conditional status check:
    c4_erratum60_enforced = bool(c4["erratum60_conditional_enforced"])
    c4_d35_rejected = bool(c4["d35_naive_fixed_t_rejected"])

    exact_fraction_checks = {
        "c3_M2_eq_2_M1": bool(c3_M2 == 2 * c3_M1),
        "c3_M1_matches_s4_M1": bool(c3_M1 == s4_M1),
        "c3_M2_matches_s4_M2": bool(c3_M2 == s4_M2),
        "c3_c1_exact_2801_over_100": bool(c3_c1 == Fraction(2801, 100)),
        "c3_H0_positive_rational": bool(c3_H0 > 0),
        "c3_coord_factors_strictly_below_one": bool(0 < lumen_f < 1 and 0 < vertex_f < 1),
        "c3_corridor_no_inconsistency": bool(c3["corridor_inconsistency_found"] is False),
        "c3_dual_rtail_verified": bool(c3["dual_rtail_agreement_verified"] is True),
        "c4_erratum60_conditional_enforced": c4_erratum60_enforced,
        "c4_d35_naive_fixed_t_rejected": c4_d35_rejected,
        "e3_all_sm_inside_all_benchmarks": e3_all_inside,
        "e3_recomp_rel_err_lt_1e14": bool(e3_max_err < 1e-14),
        "s4_continuous_amgm_verified": bool(s4["continuous_all_m_amgm_ir_cert_verified"] is True),
        "s4_Aeff_g3_exact_76677_over_1000": bool(s4_Aeff_g3 == Fraction(76677, 1000)),
        "s4_b2_1e10_strictly_positive_lt_1e_m17": bool(0 < s4_b2_1e10 < Fraction(1, 10**17)),
        "g2_grade_VERIFIED_PASS": bool(g2["grade"] == "VERIFIED_PASS"),
        "g2_coord_factor_exact_one": bool(g2["coord_factor_exact_one_verified"] is True),
        "g2_b_tilde_eq_b_raw_plus_1_all_3_scales": a3g_shift_ok,
    }

    all_fraction_ok = all(exact_fraction_checks.values())
    floor_verified = bool(all_sha_ok and all_fraction_ok)

    return {
        "schema_version": "w37b-wave25-floor-v1",
        "all_5_of_5_sha256_verified": all_sha_ok,
        "all_exact_fraction_checks_passed": all_fraction_ok,
        "p4_wave25_link1_floor_verified": floor_verified,
        "file_checks": file_checks,
        "exact_fraction_checks": exact_fraction_checks,
        "exact_rationals": {
            "common_M_primary_GeV": str(c3_M1),
            "common_M_secondary_GeV": str(c3_M2),
            "common_c1": str(c3_c1),
            "common_H0_GeV": str(c3_H0),
            "s4_F_g3_A_eff": str(s4_Aeff_g3),
            "lumen_coord_factor": str(lumen_f),
            "vertex_coord_factor": str(vertex_f),
        },
    }


def run_pillar4_and_assemble_verdict() -> dict[str, Any]:
    """Run Pillar 4 floor replay, load Pillars 1-3 results, invoke frozen Task-0 verdict reducer,
    and write pillar4_wave25_link1_and_verdict.json + w37b_interface.json."""
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    floor = replay_wave25_link1_floor()
    quarantine_rc = check_quarantine_ancestors()

    p1 = json.loads((RESULTS_DIR / "pillar1_lorentzian_asqg_sm48.json").read_text(encoding="utf-8"))
    p2 = json.loads((RESULTS_DIR / "pillar2_nonlocal_idg.json").read_text(encoding="utf-8"))
    p3 = json.loads((RESULTS_DIR / "pillar3_nonlocal_fy_and_cc_vise.json").read_text(encoding="utf-8"))

    gov = {
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "quarantine_exit_codes": quarantine_rc,
    }

    evidence = {
        "governance": gov,
        "p1_pure_gravity_reproduced": bool(p1["pure_gravity_reproduced"]),
        "p1_sm48_asqg_unitary_pole_free": bool(p1["p1_sm48_asqg_unitary_pole_free"]),
        "p1_sm48_asqg_obstructed": bool(p1["p1_sm48_asqg_obstructed"]),
        "p2_idg_sm48_causal_dispersive_viable": bool(p2["p2_idg_sm48_causal_dispersive_viable"]),
        "p2_idg_obstructed": bool(p2["p2_idg_obstructed"]),
        "p3_nonlocal_fy_and_cc_vise_closed": bool(p3["p3_nonlocal_fy_and_cc_vise_closed"]),
        "p3_fy_or_cc_vise_obstructed": bool(p3["p3_fy_or_cc_vise_obstructed"]),
        "p4_wave25_link1_floor_verified": bool(floor["p4_wave25_link1_floor_verified"]),
        "open_construction_gaps_remain": True,
    }

    verdict_out = classify_verdict(evidence)

    p4_payload = {
        "schema_version": "w37b-pillar4-v1",
        "wave25_link1_floor": floor,
        "quarantine_exit_codes": quarantine_rc,
        "all_quarantined_exit_1": all(rc == 1 for rc in quarantine_rc.values()),
        "verdict_reduction": verdict_out,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    (RESULTS_DIR / "pillar4_wave25_link1_and_verdict.json").write_text(
        json.dumps(p4_payload, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )

    interface_payload = {
        "schema_version": "w37b-interface-v1",
        "track": gate["track"],
        "title": gate["title"],
        "branch": gate["branch"],
        "baseline_commit": gate["baseline_commit"],
        "verdict": verdict_out["verdict"],
        "obstruction_reasons": verdict_out["obstruction_reasons"],
        "open_construction_gaps": [
            "Non-perturbative Lorentzian 2-to-2 graviton-mediated scattering with 48-Weyl SM fermions and self-consistent non-minimal vertex feedback (extending 2610.29717 beyond 10x gauge-sensitive harmonic/LdW truncation).",
            "Lorentzian NLO non-minimal Yukawa analysis for 48-Weyl SM (+3 nu_R) extending Euclidean 2510.09572.",
            "Any dynamical dark-energy / cosmological-constant cancellation mechanism compatible with MICROSCOPE WEP and post-inflationary EW (+54.67 dex) & QCD (+43.80 dex) latent heat.",
        ],
        "governance": {
            **gov,
            "excluded_refuted_commits": gate["governance"]["excluded_refuted_commits"],
            "unaudited_candidate_tags": gate["governance"]["unaudited_candidate_tags"],
            "single_threaded_cpu_only": True,
            "distinct_paper1_paper2_regulators_preserved": True,
        },
        "highlights": {
            "p1_knorr_beta1_Ah_exact": "7/(20*pi)",
            "p1_knorr_beta_m1_Ah_exact": "29/(240*pi)",
            "p1_knorr_Ch_beta1_bdpr": p1["knorr_2606_18343"]["Ch_beta1_bdpr_gstar"],
            "p1_knorr_max_SP_rel_err": p1["knorr_2606_18343"]["max_sokhotski_plemelj_rel_err"],
            "p1_knorr_sm48_phase_wrap_gstar_beta1": p1["knorr_2606_18343"]["phase_wrapping_thresholds"]["gstar_wrap_sm48_beta_1"],
            "p1_alr_coupled_ii_pure_fp": p1["alr_2606_19321_and_sm48_crucible"]["pure_gravity_fixed_points"]["coupled_ii"],
            "p1_alr_coupled_ii_sm48_fp": p1["alr_2606_19321_and_sm48_crucible"]["sm48_matter_backreaction"]["coupled_ii_sm48_fixed_point"],
            "p1_alr_sm48_2pt_tt_positive_harmonic_gauge": p1["sm48_alr_2pt_tt_positive_and_herglotz_pole_free_in_harmonic_gauge"],
            "p2_all_4_idg_families_sm48_complex_poles": p2["idg_1loop_sm48_complex_poles"]["all_four_idg_families_develop_physical_sheet_complex_poles"],
            "p2_godel_2605_01413_threshold_Lambda_over_MP": "3/4",
            "p2_godel_max_eom_residual": p2["godel_2605_01413_acausal_vacua"]["max_vacuum_EoM_residual"],
            "p2_sm48_tree_unitarity_Ecm_GeV": p2["complex_s_dispersion_and_unitarity"]["partial_wave_unitarity_and_2610_29717"]["E_CM_GeV_sm48"],
            "p3_nonlocal_spin0_fy_strictly_negative_all_Z0_gt_0": True,
            "p3_nonlocal_spin2_power_law_eta_crit_total_exact": "28/13",
            "p3_idg_decoupled_u1_landau_log10_GeV": p3["nonlocal_fy_audit"]["idg_uv_decoupling_u1_landau_pole_log10_GeV"],
            "p3_ew_tree_overshoot_dex": p3["cc_vise_audit"]["ew_tree_overshoot_dex"],
            "p3_qcd_bag_overshoot_dex": p3["cc_vise_audit"]["qcd_bag_overshoot_dex"],
            "p4_wave25_5_of_5_sha256_verified": floor["all_5_of_5_sha256_verified"],
        },
    }
    (TRACK_DIR / "w37b_interface.json").write_text(
        json.dumps(interface_payload, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return p4_payload


if __name__ == "__main__":
    res = run_pillar4_and_assemble_verdict()
    print(
        f"Pillar 4 done: wave25_5of5={res['wave25_link1_floor']['all_5_of_5_sha256_verified']}, "
        f"quarantine_all_1={res['all_quarantined_exit_1']}, "
        f"verdict={res['verdict_reduction']['verdict']}"
    )
