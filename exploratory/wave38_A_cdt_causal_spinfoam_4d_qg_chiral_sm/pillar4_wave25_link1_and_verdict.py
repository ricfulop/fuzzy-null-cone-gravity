"""Pillar 4 — Audited Wave 25 Link-1 Floor Live Replay, Quarantine Check, and Frozen Verdict Synthesis.

Live-replays and SHA-256-verifies all 5/5 pinned audited Wave 25 JSON artifacts on
origin/main (1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb) using exact Fraction arithmetic,
verifies git merge-base --is-ancestor exit code 1 for all 3 quarantined commits,
and invokes the frozen Task-0 verdict reducer.
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import subprocess
from fractions import Fraction
from typing import Any

import pillar1_cdt_4d_qg_sm48 as p1_mod
import pillar2_causal_lorentzian_spinfoam as p2_mod
import pillar3_w35c2_uv_host_gate as p3_mod
import verdict as frozen_verdict

TRACK_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parent.parent
RESULTS_DIR = TRACK_DIR / "results"
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"


def _strict_json_dump(data: Any, path: pathlib.Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(text, encoding="utf-8")


def _sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _dyadic_to_fraction(entry: dict[str, Any]) -> Fraction:
    man = int(entry["man"])
    exp = int(entry["exp"])
    if exp >= 0:
        return Fraction(man * (1 << exp), 1)
    return Fraction(man, 1 << (-exp))


def _check_quarantine_commits(commits: tuple[str, ...]) -> dict[str, int]:
    codes: dict[str, int] = {}
    for sha in commits:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        codes[sha] = int(proc.returncode)
    return codes


def replay_wave25_link1_floor() -> dict[str, Any]:
    """Live SHA-256 and exact Fraction replay of all 5/5 pinned Wave 25 files on origin/main."""
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]

    file_records: dict[str, Any] = {}
    loaded: dict[str, Any] = {}
    all_sha_match = True
    for key, spec in pinned.items():
        fpath = REPO_ROOT / spec["path"]
        if not fpath.exists():
            raise FileNotFoundError(f"Pinned Wave 25 file missing: {spec['path']}")
        actual_sha = _sha256_file(fpath)
        matched = actual_sha == spec["sha256"]
        if not matched:
            all_sha_match = False
        file_records[key] = {
            "path": spec["path"],
            "expected_sha256": spec["sha256"],
            "actual_sha256": actual_sha,
            "sha256_match": matched,
        }
        loaded[key] = json.loads(fpath.read_text(encoding="utf-8"))

    c3 = loaded["A5_c3"]
    c4 = loaded["A5_c4"]
    e3 = loaded["A1c_e3"]
    s4 = loaded["A2d_s4"]
    g2 = loaded["A3g_g2"]

    # Exact Fraction checks on global invariants
    common_c1 = Fraction(c3["common_c1"])
    common_m_primary = Fraction(c3["common_M_primary_GeV"])
    s4_m_primary = Fraction(s4["common_M_primary_GeV"])
    assert common_c1 == Fraction(2801, 100)
    assert common_m_primary == s4_m_primary
    assert c3["corridor_inconsistency_found"] is False
    assert c3["naive_fixed_t_bound_used"] is False
    assert c3["sm_positive_control_common_scale_pass"] is True

    # A5 c4 Erratum-60 & mutation checks
    err60 = c4["erratum60_status"]
    assert err60["core_link_1_status"] == "PARTIAL"
    assert err60["link1_full_pass_granted"] is False
    assert err60["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert c4["mutations_passed"] == 30
    assert c4["mutations_total"] == 30
    assert c4["mutation_escaped"] is False
    assert c4["link1_pass_forged"] is False

    # A1c e3, A2d s4, A3g g2 global flags
    assert e3["all_sm_inside_all_benchmarks"] is True
    assert s4["continuous_all_m_amgm_ir_cert_verified"] is True
    assert g2["grade"] == "VERIFIED_PASS"

    # Per-scheme exact Fraction hierarchy replay across 1e-6, 1e-10, H0_over_me
    schemes = ("1e-6", "1e-10", "H0_over_me")
    scheme_checks: dict[str, Any] = {}
    all_schemes_verified = True
    pure_g2_exact_ref = Fraction(3243, 125)

    for sch in schemes:
        c3_s = c3["per_mir_scheme"][sch]
        e3_s = e3["ir_impact_parameter_ceilings"][sch]
        s4_s = s4["functionals"]["F_g4_imp"]["per_mir_scheme"][sch]
        g2_raw_int = int(g2["a5_pinned_pending_channel_intake"]["b_raw_Mb_max_binding"][sch])

        a5_raw_mb = Fraction(c3_s["common_bmax_Mb_linear_dimless"])
        a5_b_tilde = Fraction(c3_s["common_bmax_tilde_dimless"])
        a5_b_gev_inv = Fraction(c3_s["common_bmax_physical_GeV_inv"])
        m_ir_over_m = Fraction(c3_s["m_IR_over_M"])

        # Exact algebraic identity: b_phys [GeV^-1] == (M*b) / M [GeV]
        a5_b_gev_inv_recomp = a5_raw_mb / common_m_primary
        a5_phys_identity_exact = a5_b_gev_inv == a5_b_gev_inv_recomp

        # Exact cross-file equality for A2d and A3g raw Mb caps
        a2d_raw_mb = Fraction(s4_s["b_lin_max_int"], 1)
        a2d_c3_raw_mb = Fraction(c3_s["channel_bmax_raw_Mb_caps"]["hh_a2b_dd_corridor"])
        a3g_raw_mb = Fraction(g2_raw_int, 1)
        a3g_c3_raw_mb = Fraction(c3_s["channel_bmax_raw_Mb_caps"]["hpsi_u1_ir_control"])

        a1c_b_tilde_lb = _dyadic_to_fraction(e3_s["b_tilde_max_lb"])
        a1c_b_phys_lb = _dyadic_to_fraction(e3_s["b_phys_max_GeV_inv_lb"])
        a1c_pure_g2_mg_ub = _dyadic_to_fraction(e3_s["per_benchmark"]["pure_g2_sharp"]["M_g_ub"])

        # Exact rational ordering: A5 binding < A1c lower bound, and A5 raw Mb < A2d raw Mb < A3g raw Mb
        hierarchy_exact = (
            a5_phys_identity_exact
            and (a2d_raw_mb == a2d_c3_raw_mb)
            and (a3g_raw_mb == a3g_c3_raw_mb)
            and (a5_b_tilde < a1c_b_tilde_lb)
            and (a5_b_gev_inv < a1c_b_phys_lb)
            and (a5_raw_mb < a2d_raw_mb < a3g_raw_mb)
            and (abs(a1c_pure_g2_mg_ub - pure_g2_exact_ref) < Fraction(1, 10**6))
        )
        if not hierarchy_exact:
            all_schemes_verified = False

        scheme_checks[sch] = {
            "m_IR_over_M": f"{m_ir_over_m.numerator}/{m_ir_over_m.denominator}",
            "A5_binding_channel": c3_s["binding_channel"],
            "A5_binding_tilde_b": f"{a5_b_tilde.numerator}/{a5_b_tilde.denominator}",
            "A5_raw_Mb": f"{a5_raw_mb.numerator}/{a5_raw_mb.denominator}",
            "A5_b_GeV_inv": f"{a5_b_gev_inv.numerator}/{a5_b_gev_inv.denominator}",
            "A5_b_GeV_inv_float": float(a5_b_gev_inv),
            "A5_phys_identity_exact": a5_phys_identity_exact,
            "A2d_raw_Mb": int(a2d_raw_mb),
            "A3g_raw_Mb": int(a3g_raw_mb),
            "A1c_b_tilde_lb_float": float(a1c_b_tilde_lb),
            "A1c_b_GeV_inv_lb_float": float(a1c_b_phys_lb),
            "A1c_pure_g2_M_g_ub_float": float(a1c_pure_g2_mg_ub),
            "A1c_pure_g2_exact_ref": "3243/125",
            "hierarchy_A5_lt_A2d_A3g_A1c_exact": hierarchy_exact,
        }

    verified = all_sha_match and all_schemes_verified
    return {
        "baseline_commit": gate["baseline_commit"],
        "all_5_of_5_sha256_verified": all_sha_match,
        "all_3_schemes_exact_fraction_verified": all_schemes_verified,
        "link1_floor_live_verified": verified,
        "common_c1_exact": "2801/100",
        "common_M_primary_GeV_exact": f"{common_m_primary.numerator}/{common_m_primary.denominator}",
        "erratum60_status": err60,
        "a5_c4_mutations_killed": f"{c4['mutations_passed']}/{c4['mutations_total']}",
        "a1c_all_sm_inside_all_benchmarks": e3["all_sm_inside_all_benchmarks"],
        "a2d_all_m_amgm_verified": s4["continuous_all_m_amgm_ir_cert_verified"],
        "a3g_grade": g2["grade"],
        "pinned_files": file_records,
        "schemes": scheme_checks,
        "new_amplitude_matched": False,
    }


def run_pillar4_and_verdict(
    p1: dict[str, Any] | None = None,
    p2: dict[str, Any] | None = None,
    p3: dict[str, Any] | None = None,
    write_output: bool = True,
) -> dict[str, Any]:
    if p1 is None:
        p1_path = RESULTS_DIR / "p1_cdt_results.json"
        p1 = json.loads(p1_path.read_text(encoding="utf-8")) if p1_path.exists() else p1_mod.run_pillar1(True)
    if p2 is None:
        p2_path = RESULTS_DIR / "p2_spinfoam_results.json"
        p2 = json.loads(p2_path.read_text(encoding="utf-8")) if p2_path.exists() else p2_mod.run_pillar2(True)
    if p3 is None:
        p3_path = RESULTS_DIR / "p3_w35c2_host_gate.json"
        p3 = json.loads(p3_path.read_text(encoding="utf-8")) if p3_path.exists() else p3_mod.run_pillar3(p1, p2, True)

    link1 = replay_wave25_link1_floor()
    quarantine_codes = _check_quarantine_commits(frozen_verdict.QUARANTINED_COMMITS)
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))

    governance = dict(gate["governance"])
    governance["quarantine_exit_codes"] = quarantine_codes

    evidence = {
        "governance": governance,
        "p1_cdt_minisuperspace_and_flow_reproduced": bool(p1["p1_cdt_minisuperspace_and_flow_reproduced"]),
        "p1_cdt_48w_uv_host_viable": bool(p1["p1_cdt_48w_uv_host_viable"]),
        "p1_cdt_obstructed": bool(p1["p1_cdt_obstructed"]),
        "p2_spinfoam_toller_and_flatness_reproduced": bool(p2["p2_spinfoam_toller_and_flatness_reproduced"]),
        "p2_spinfoam_48w_uv_host_viable": bool(p2["p2_spinfoam_48w_uv_host_viable"]),
        "p2_spinfoam_obstructed": bool(p2["p2_spinfoam_obstructed"]),
        "p3_w35c2_four_criteria_host_found": bool(p3["p3_w35c2_four_criteria_host_found"]),
        "p3_w35c2_both_discrete_models_obstructed": bool(p3["p3_w35c2_both_discrete_models_obstructed"]),
        "p4_wave25_link1_floor_verified": bool(link1["link1_floor_live_verified"]),
        "open_construction_gaps_remain": True,
    }

    verdict_payload = frozen_verdict.classify_verdict(evidence)

    open_gaps = [
        "4D CDT: higher-volume Monte Carlo simulations near A-C_dS resolving whether beta/(4*nu_UV) < 1/4 and (alpha-2*beta)/(4*nu_UV) > 1/2 survive hysteresis, plus any confirmed local 4D spin-2 1/r^2 curvature two-point function.",
        "Causal Lorentzian Spinfoams (2601.23162v1): proof of vertex finiteness with Toller poles, degenerate/vector boundary saddles, and multi-vertex continuum refinement connecting the 2602.18665 topological UV fixed point to IR Regge gravitons without destroying the area gap via gamma -> 0.",
        "Chiral 48-Weyl SM coupling: any background-independent discrete 4D construction evading Nielsen-Ninomiya doubling (1507.01232) without invoking a 5D APS bulk (W35-C2) or breaking gauge invariance.",
        "Cosmological constant: any dynamical mechanism in CDT or spinfoams stabilizing Lambda_obs ~ 10^-122 M_P^2 across str[a_0]=-68 quartic vacuum energy and post-inflationary EW (+54.67 dex) / QCD (+43.80 dex) transitions.",
    ]

    p4_result = {
        "schema_version": "w38a-pillar4-v1",
        "track": "W38-A",
        "pillar": "P4_wave25_link1_floor_crosscheck_and_lean",
        "wave25_link1_replay": link1,
        "quarantine_ancestor_exit_codes": quarantine_codes,
        "verdict_output": verdict_payload,
        "open_construction_gaps": open_gaps,
    }

    interface = {
        "schema_version": "w38a-interface-v1",
        "track": "W38-A",
        "title": gate["title"],
        "branch": gate["branch"],
        "baseline_commit": gate["baseline_commit"],
        "verdict": verdict_payload["verdict"],
        "obstruction_reasons": verdict_payload["obstruction_reasons"],
        "open_construction_gaps": open_gaps,
        "governance": governance,
        "highlights": {
            "p1_cdt_delta0_exact": p1["minisuperspace_exact"]["delta_0_exact"],
            "p1_cdt_omega0_exact": p1["minisuperspace_exact"]["omega_0_exact"],
            "p1_cdt_max_el_err": p1["minisuperspace_exact"]["euler_lagrange_checks"]["round_S4_omega0"][
                "max_euler_lagrange_abs_err"
            ],
            "p1_cdt_spectral_dim_uv": p1["spectral_dimension"]["D_S_sigma_to_0_exact_from_fit"],
            "p1_cdt_2408_eta_t_margin_avg": p1["cdt_frg_continuum_audit"]["ac_ds_scaling_fits"]["average_eq51"][
                "at_time_collapse_margin"
            ],
            "p1_cdt_liv_fine_tuning_dex_lhaaso": p1["foliation_liv_chiral_sm_cc_audit"][
                "radiative_liv_percolation_grqc_0403053"
            ]["exponential_exp_minus_x"]["fine_tuning_dex_vs_lhaaso"],
            "p1_cdt_3d_net_chirality": p1["foliation_liv_chiral_sm_cc_audit"]["chiral_sm48_triangulation_audit"][
                "spatial_3d_net_chirality"
            ],
            "p2_toller_max_add_err": p2["toller_t_matrix_verification"]["max_additive_identity_abs_err"],
            "p2_toller_max_pole_err": p2["toller_t_matrix_verification"]["max_toller_pole_cancellation_err"],
            "p2_barrett_crane_max_err": p2["toller_t_matrix_verification"]["barrett_crane_livine_oriti_max_err"],
            "p2_4simplex_configs_total_causal_cocausal_noncausal": [1024, 16, 16, 992],
            "p2_flatness_solar_horizon_simplices_log10": p2["flatness_propagator_melon_sm48_audit"][
                "flatness_problem_audit"
            ]["solar_horizon_min_4simplices_log10"],
            "p2_melon_deg_rank_drop": p2["flatness_propagator_melon_sm48_audit"]["propagator_and_melon_audit"][
                "riello_1302_1781_deg_rank_drop"
            ],
            "p2_area_gap_gamma_bh_lP2": p2["flatness_propagator_melon_sm48_audit"][
                "area_gap_boost_chiral_sm_cc_audit"
            ]["area_gap_at_gamma_bh_lP2"],
            "p2_dS_horizon_area_quanta_log10": p2["flatness_propagator_melon_sm48_audit"][
                "area_gap_boost_chiral_sm_cc_audit"
            ]["log10_dS_horizon_area_quanta"],
            "p3_cdt_w35c2_criteria_passed": p3["cdt_w35c2_scorecard"]["criteria_passed"],
            "p3_spinfoam_w35c2_criteria_passed": p3["causal_spinfoam_w35c2_scorecard"]["criteria_passed"],
            "p3_sm48_c_weyl_exact": p3["sm48_exact_invariants"]["c_weyl_exact"],
            "p3_sm48_str_a0_exact": p3["sm48_exact_invariants"]["str_a0_exact"],
            "p4_wave25_5_of_5_sha256_verified": link1["all_5_of_5_sha256_verified"],
            "p4_wave25_3_of_3_schemes_exact_fraction_verified": link1["all_3_schemes_exact_fraction_verified"],
        },
    }

    if write_output:
        _strict_json_dump(p4_result, RESULTS_DIR / "p4_wave25_link1_and_verdict.json")
        _strict_json_dump(interface, TRACK_DIR / "w38a_interface.json")

    return p4_result


if __name__ == "__main__":
    p3_out = p3_mod.run_pillar3(write_output=True)
    p4_out = run_pillar4_and_verdict(p3=p3_out, write_output=True)
    print(
        json.dumps(
            {
                "verdict": p4_out["verdict_output"]["verdict"],
                "obstruction_reasons": p4_out["verdict_output"]["obstruction_reasons"],
                "wave25_5_of_5_sha256": p4_out["wave25_link1_replay"]["all_5_of_5_sha256_verified"],
                "wave25_3_of_3_schemes": p4_out["wave25_link1_replay"]["all_3_schemes_exact_fraction_verified"],
                "quarantine_exit_codes": p4_out["quarantine_ancestor_exit_codes"],
            },
            indent=2,
        )
    )
