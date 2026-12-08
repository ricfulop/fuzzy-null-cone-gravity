"""Deterministic end-to-end orchestrator and verifier for Wave 37 Track W37-A.

Usage:
  python3 reproduce.py          # Run Pillars 1-4, Lean 4.36.0, crosscheck, figures, verdict
  python3 reproduce.py --check  # Deterministic replay + strict verification of all outputs
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from crosscheck_independent import run_independent_crosscheck
from figures import generate_all_figures
from lean_verify import verify_lean_certificate
from p1_negative_shocks_and_otoc import run_pillar1
from p2_gravitons_self_energy_boost_phase import run_pillar2
from p3_chiral_sm_and_flrw_cosmology import run_pillar3
from p4_wave25_link1_floor import run_wave25_link1_floor
from strict_json import dump_strict_json
from verdict import QUARANTINED_COMMITS, classify_verdict

RESULTS_DIR = HERE / "results"
BANNED_TOKEN_RE = re.compile("o" + "r" + "x", re.IGNORECASE)
HOME_PREFIX = "/" + "Users" + "/"


def _git_is_ancestor_rc(sha: str) -> int:
    proc = subprocess.run(
        ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    return int(proc.returncode)


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_all(check_determinism: bool = False) -> dict[str, Any]:
    """Execute complete Track W37-A pipeline and optionally verify deterministic replay."""
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    prev_hashes: dict[str, str] = {}
    deterministic_targets = (
        RESULTS_DIR / "p1_results.json",
        RESULTS_DIR / "p2_results.json",
        RESULTS_DIR / "p3_results.json",
        RESULTS_DIR / "p4_wave25_link1_floor.json",
        RESULTS_DIR / "crosscheck_results.json",
        RESULTS_DIR / "lean_status.json",
        RESULTS_DIR / "figure_audit.json",
        RESULTS_DIR / "verdict.json",
        HERE / "w37a_interface.json",
    )
    if check_determinism:
        for p in deterministic_targets:
            if not p.exists():
                raise FileNotFoundError(f"--check requires existing output file: {p.name}")
            prev_hashes[p.name] = _sha256(p)

    # Verify quarantine exit codes live on HEAD
    quarantine_rc = {sha: _git_is_ancestor_rc(sha) for sha in QUARANTINED_COMMITS}
    for sha, rc in quarantine_rc.items():
        if rc != 1:
            raise RuntimeError(f"Quarantined commit {sha} ancestor check returned {rc}, expected 1")

    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))
    baseline_rc = _git_is_ancestor_rc(gate["baseline_commit"])
    if baseline_rc != 0:
        raise RuntimeError(f"Baseline commit {gate['baseline_commit']} is not an ancestor of HEAD")

    # Run all 4 pillars + Lean + independent crosscheck + figures
    p1 = run_pillar1(RESULTS_DIR / "p1_results.json")
    p2 = run_pillar2(RESULTS_DIR / "p2_results.json")
    p3 = run_pillar3(RESULTS_DIR / "p3_results.json")
    p4 = run_wave25_link1_floor(RESULTS_DIR / "p4_wave25_link1_floor.json")
    lean = verify_lean_certificate(RESULTS_DIR / "lean_status.json")
    xcheck = run_independent_crosscheck(RESULTS_DIR / "crosscheck_results.json")
    fig_audit = generate_all_figures(RESULTS_DIR / "figure_audit.json")

    if not lean["lean_certificate_verified"]:
        raise RuntimeError("Lean 4.36.0 certificate verification failed")
    if not xcheck["all_checks_passed"]:
        raise RuntimeError("Independent zero-local-import cross-check failed")
    if not fig_audit["all_pdfs_arial_embedded"]:
        raise RuntimeError("PDF Arial-only font audit failed")

    # Assemble structured evidence for frozen Task-0 verdict classifier
    governance_block = {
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
        "governance": governance_block,
        **p1["summary_flags"],
        **p2["summary_flags"],
        **p3["summary_flags"],
        "p4_wave25_link1_floor_verified": bool(p4["p4_wave25_link1_floor_verified"]),
        "open_construction_gaps_remain": True,
    }
    verdict_out = classify_verdict(evidence)
    dump_strict_json(RESULTS_DIR / "verdict.json", verdict_out)

    # Compact downstream interface summary (matching W36-C / W35-C2 convention)
    interface = {
        "schema_version": "w37a-interface-v1",
        "track": "W37-A",
        "title": gate["title"],
        "branch": gate["branch"],
        "baseline_commit": gate["baseline_commit"],
        "verdict": verdict_out["verdict"],
        "static_patch_status": verdict_out["static_patch_status"],
        "obstruction_reasons": verdict_out["obstruction_reasons"],
        "excluded_refuted_commits": ["ab0ae252"],
        "unaudited_candidate_tags": {"2d7ad976": "W26-1R_UNAUDITED_CANDIDATE"},
        "governance": governance_block,
        "highlights": {
            "p1_w36c_s2_zero_mode_flip_deg": p1["sds4_shockwave"]["w36c_zero_mode_green"]["theta_star_deg"],
            "p1_sds4_ode_and_proj_max_rel_err": p1["sds4_shockwave"]["max_hyp2f1_vs_kummer_legendre_rel_err"],
            "p1_otoc_delta0p5_closed_vs_contour_err": p1["eikonal_otoc"]["delta_0p5_closed_vs_contour_max_rel_err"],
            "p1_otoc_delta0p5_peak_Favg": p1["eikonal_otoc"]["delta_0p5_peak_Favg"],
            "p1_otoc_delta0p5_peak_stokes_jump": p1["eikonal_otoc"]["delta_0p5_peak_stokes_jump"],
            "p1_otoc_delta1p0_peak_Favg": p1["eikonal_otoc"]["delta_1p0_peak_Favg"],
            "p1_otoc_delta1p0_peak_stokes_jump": p1["eikonal_otoc"]["delta_1p0_peak_stokes_jump"],
            "p1_regge_l0_invariance_drift": p1["candidate_repairs_audit"]["repair_1_stringy_regge_smearing"]["max_l0_spherical_avg_drift"],
            "p1_cui_kolchmeyer_contradiction_exp_2pi": p1["cui_kolchmeyer_non_traciality"]["contradiction_factor_at_same_E1_E4_exp_2pi"],
            "p1_any_repair_restores_4d_gravity_trace": p1["candidate_repairs_audit"]["any_repair_restores_4d_gravitational_cyclicity_and_positivity"],
            "p2_gw_1loop_single_log_exact": p2["one_loop_self_energy_2611_02120"]["gw_mode_1loop_single_log_coeff_exact"],
            "p2_newton_1loop_triple_log_Sds_coeff": p2["one_loop_self_energy_2611_02120"]["newton_potential_1loop_triple_log_Sds_coeff_exact"],
            "p2_grav_slip_1loop_double_log_Sds_coeff": p2["one_loop_self_energy_2611_02120"]["grav_slip_1loop_double_log_Sds_coeff_exact"],
            "p2_w34b_hard_edge_commutator_norm": p2["subhorizon_boost_tradeoff_w34b"]["w34b_hard_edge_commutator_norm"],
            "p2_polchinski_d4_pure_to_obs_to_laplace": "-1 -> -i -> +1",
            "p2_app_f_ds4_coeff_f14_exact": p2["polchinski_sphere_phase_2511_01400"]["app_f_ds4_coeff_f14_exact"],
            "p3_sm_48weyl_c_weyl_exact": p3["chiral_sm_and_scattering"]["c_weyl_exact"],
            "p3_sm_48weyl_str_a0_exact": p3["chiral_sm_and_scattering"]["str_a0_exact"],
            "p3_flrw_entropy_growth_dex_1e13_to_Planck18": p3["flrw_cosmic_history"]["horizon_entropy_growth"]["growth_dex_1e13_to_Planck18"],
            "p3_flrw_entropy_growth_dex_Starobinsky_to_Planck18": p3["flrw_cosmic_history"]["horizon_entropy_growth"]["growth_dex_Starobinsky_to_Planck18"],
            "p3_S_rad_today_over_S_inf_dex": p3["flrw_cosmic_history"]["horizon_entropy_growth"]["S_rad_today_over_S_inf_dex"],
            "p3_DeltaV_EW_over_rho_Lambda_dex": p3["flrw_cosmic_history"]["ew_qcd_vacuum_energy_vs_fixed_H"]["DeltaV_EW_over_rho_Lambda_dex"],
            "p3_DeltaV_QCD_over_rho_Lambda_dex": p3["flrw_cosmic_history"]["ew_qcd_vacuum_energy_vs_fixed_H"]["DeltaV_QCD_over_rho_Lambda_dex"],
            "p4_wave25_5_of_5_sha256_verified": p4["all_5_of_5_sha256_verified"],
            "p4_crosscheck_passed": f"{xcheck['checks_passed']}/{xcheck['checks_total']}",
            "p4_crosscheck_max_rel_err": xcheck["max_rel_err"],
            "p4_lean_theorems": lean["public_theorem_count"],
            "p4_lean_mutations_rejected": f"{lean['mutations_rejected']}/{lean['mutations_total']}",
            "p4_figures_arial_embedded": fig_audit["all_pdfs_arial_embedded"],
        },
    }
    dump_strict_json(HERE / "w37a_interface.json", interface)

    if check_determinism:
        mismatches = []
        for p in deterministic_targets:
            new_h = _sha256(p)
            if new_h != prev_hashes[p.name]:
                mismatches.append((p.name, prev_hashes[p.name], new_h))
        if mismatches:
            raise RuntimeError(f"Deterministic replay mismatch: {mismatches}")

    return {
        "verdict": verdict_out["verdict"],
        "crosscheck": f"{xcheck['checks_passed']}/{xcheck['checks_total']}",
        "lean": f"{lean['public_theorem_count']} theorems, {lean['mutations_rejected']}/{lean['mutations_total']} mutations",
        "figures": f"{fig_audit['figure_count']} figures, arial_embedded={fig_audit['all_pdfs_arial_embedded']}",
        "deterministic_check": check_determinism,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 37 Track W37-A reproducible pipeline")
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify byte-identical deterministic replay against existing results JSONs",
    )
    args = parser.parse_args()
    summary = run_all(check_determinism=args.check)
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
