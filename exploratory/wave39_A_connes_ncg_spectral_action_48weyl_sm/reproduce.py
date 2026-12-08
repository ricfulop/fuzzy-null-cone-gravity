"""Deterministic end-to-end reproduction and --check runner for Wave 39 Track W39-A.

Runs Pillars 1-4, AST-verified zero-local-import crosscheck, frozen Task-0 verdict
evaluation, publication figure generation + pdffonts Arial audit, and writes
results/summary_verdict.json and w39a_interface.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from typing import Any

from crosscheck_independent import run_independent_crosscheck
from figures import generate_all_figures
from p1_spectral_triple_and_heat_kernel import run_pillar1
from p2_phenomenology_gravity_cc import run_pillar2
from p3_lorentzian_nonlocal_quantization import run_pillar3
from p4_wave25_and_lean import run_pillar4
from strict_json import BANNED_ACRONYM, HOME_LEAK_TOKEN, dumps_strict, write_strict_json
from verdict import evaluate_verdict, load_design_gate

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"


def _check_quarantine_ancestry(quarantined: list[str]) -> dict[str, int]:
    codes: dict[str, int] = {}
    for sha in quarantined:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
        )
        codes[sha] = proc.returncode
    return codes


def _build_evidence_and_verdict(
    gate: dict[str, Any],
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    xc: dict[str, Any],
    q_codes: dict[str, int],
) -> tuple[dict[str, Any], dict[str, Any]]:
    gov = {
        "baseline_commit": gate["baseline_commit"],
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "single_threaded_cpu_only": True,
        "distinct_paper1_paper2_regulators_preserved": True,
        "quarantine_all_non_ancestors": all(c == 1 for c in q_codes.values()),
    }
    p4_in = dict(p4["verdict_inputs_partial"])
    p4_in["crosscheck_zero_local_imports_and_pass"] = xc["crosscheck_zero_local_imports_and_pass"]

    evidence = {
        "governance": gov,
        "pillar1": p1["verdict_inputs"],
        "pillar2": p2["verdict_inputs"],
        "pillar3": p3["verdict_inputs"],
        "pillar4": p4_in,
    }
    verdict_res = evaluate_verdict(evidence, gate)
    return evidence, verdict_res


def _build_interface(
    gate: dict[str, Any],
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    xc: dict[str, Any],
    fig_audit: dict[str, Any],
    verdict_res: dict[str, Any],
    q_codes: dict[str, int],
) -> dict[str, Any]:
    tri2 = p2["gauge_unification_and_repairs"]["sm_2loop_triangle"]
    higgs = p2["higgs_and_sigma_stabilization"]
    grav = p2["gravity_weyl_ghost_and_cc"]
    cc = grav["cosmological_constant_audit"]
    bv = p3["barvinsky_vilkovisky_nonlocal_audit"]
    lean = p4["lean_certificate"]

    return {
        "schema_version": "w39a-interface-v1",
        "track": "W39-A",
        "title": gate["title"],
        "branch": gate["branch"],
        "baseline_commit": gate["baseline_commit"],
        "verdict": verdict_res["verdict"],
        "integrity_passed": verdict_res["integrity_passed"],
        "obstruction_reasons": verdict_res["obstruction_reasons"],
        "open_construction_gaps": [
            "Minimal CCM 2-loop SM gauge couplings miss unification by 3.42 decades (10.89% midpoint spread); Pati-Salam (1507.08161) repairs unification at m_R ~ 10^11-10^13 GeV only by dropping the order-one condition, while spectral B-L (2012.11196) algebraically violates lam_2 < lam_1.",
            "No Lorentzian bosonic spectral action exists for hyperbolic Dirac operators D_M (non-compact resolvent; Barrett hep-th/0608221, twisted 2002.11700, Krein Connes-Lott 2010.04960 omits gravity).",
            "No non-perturbative Lorentzian quantum gravitational path integral is supplied (2511.05909 volume quantization is purely Euclidean/kinematic and matrix Feynman rules are on flat Euclidean R^4 with gravity off).",
            "Zero dynamical screening (0.00 dex) of EW (+54.67 dex) and QCD (+43.80 dex) post-inflationary latent heat, on top of the scale-independent Cauchy-Schwarz bare CC floor +119.73 dex.",
        ],
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "link1_global_verdict": "LINK1-CONDITIONAL",
            "link1_full_pass": False,
            "link3_full_pass": False,
            "link4_day0_pass": False,
            "gate5_credit": "OPEN",
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "quarantine_exit_codes": q_codes,
            "excluded_refuted_commits": ["ab0ae252"],
            "unaudited_candidate_tags": {"2d7ad976": "W26-1R_UNAUDITED_CANDIDATE"},
            "single_threaded_cpu_only": True,
            "distinct_paper1_paper2_regulators_preserved": True,
        },
        "highlights": {
            "p1_dim_H_F": p1["finite_spectral_triple"]["dim_H_F"],
            "p1_n_weyl_fermions": p1["finite_spectral_triple"]["n_weyl_fermions"],
            "p1_ko_dim_mod_8": p1["finite_spectral_triple"]["ko_dimension_mod_8"],
            "p1_order0_max_err": p1["finite_spectral_triple"]["axiom_errors"]["order_zero_max_error_576_pairs"],
            "p1_order1_max_err": p1["finite_spectral_triple"]["axiom_errors"]["order_one_max_error_576_pairs"],
            "p1_gut_u1_norm_exact": p1["finite_spectral_triple"]["unimodularity_and_hypercharges"]["gut_u1_normalization_exact"],
            "p1_a4_C2_eucl_over_pi2_exact": p1["seeley_dewitt_heat_kernel"]["ccm_48weyl_spectral_action_exact"]["a4_f0_C2_eucl_over_pi2"],
            "p1_a4_E4_eucl_over_pi2_exact": p1["seeley_dewitt_heat_kernel"]["ccm_48weyl_spectral_action_exact"]["a4_f0_E4_eucl_over_pi2"],
            "p1_s2xs2_a4_rel_err": p1["seeley_dewitt_heat_kernel"]["bare_eigenvalue_s2xs2_verification"]["a4_rel_err"],
            "p1_internal_spectral_torsion_abs": p1["finite_spectral_triple"]["internal_spectral_torsion_2511_08159"]["torsion_functional_abs"],
            "p2_sm_2loop_triangle_width_dex": tri2["triangle_width_decades"],
            "p2_sm_2loop_midpoint_spread_pct": tri2["midpoint_rel_alpha_inv_spread"] * 100.0,
            "p2_sm_2loop_instability_log10_GeV": higgs["pure_sm_2loop_vacuum_instability"]["log10_instability_scale"],
            "p2_minimal_ccm_mH_2loop_range_GeV": higgs["minimal_ccm_higgs_range_GeV"],
            "p2_sigma_singlet_can_reach_125GeV": higgs["sigma_singlet_can_reconcile_125GeV"],
            "p2_bl_spectral_max_lam1_over_lam2_exact": p2["gauge_unification_and_repairs"]["bl_spectral_2012_11196_obstruction"]["scenario_A_max_lam1_over_lam2_exact"],
            "p2_ccm_1e16_alpha0_eucl": grav["ghost_benchmarks"][1]["alpha_0_eucl"],
            "p2_ccm_1e16_alpha0_lor": grav["ghost_benchmarks"][1]["alpha_0_lor_mostly_plus"],
            "p2_ccm_1e16_M2_bare_over_MP": grav["ghost_benchmarks"][1]["M2_bare_over_MP"],
            "p2_ccm_1e16_M2_rg_mZ_sm48_over_MP": grav["ghost_benchmarks"][1]["rg_M2_at_mZ_grav_sm48_over_MP"],
            "p2_stelle_A1c_breach_M_over_M2": grav["exact_gravitational_identities"]["stelle_A1c_breach_M_over_M2_float"],
            "p2_cc_cauchy_schwarz_floor_dex": cc["cauchy_schwarz_floor_overshoot_dex"],
            "p2_ew_tree_latent_heat_dex": cc["ew_tree_latent_heat_dex"],
            "p2_qcd_bag_latent_heat_dex": cc["qcd_bag_latent_heat_dex"],
            "p3_bv_eucl_tachyon_z_star": bv["exact_gaussian_cutoff_eucl_tachyon_zero"]["z_star_float"],
            "p3_bv_eucl_tachyon_rel_res": bv["exact_gaussian_cutoff_eucl_tachyon_zero"]["relative_residue_vs_graviton"],
            "p3_bv_complex_pairs_certified": bv["complex_plane_conjugate_zero_tower"]["n_complex_pairs_certified"],
            "p3_bv_uv_limit_exact": bv["non_propagating_uv_asymptotics_1312_2235"]["uv_limit_exact"],
            "p3_bv_timelike_s100_log10_absK": bv["lorentzian_timelike_exponential_blowup"]["checks"][-1]["log10_abs_K_kin"],
            "p4_wave25_5_of_5_verified": p4["wave25_pinned_floor"]["wave25_all_5_sha256_and_fractions_verified"],
            "p4_crosscheck_passed": xc["crosscheck_zero_local_imports_and_pass"],
            "p4_lean_theorems": lean["theorem_count"],
            "p4_lean_live_mutations_rejected": lean["live_mutations_rejected"],
            "p4_lean_zero_classical_choice": lean["kernel_axiom_audit_zero_classical_choice"],
            "figures_all_arial_only_and_embedded": fig_audit["all_arial_only_and_embedded"],
        },
    }


def run_all(check_mode: bool = False) -> dict[str, Any]:
    gate = load_design_gate()
    q_codes = _check_quarantine_ancestry(gate["quarantined_commits"])

    tracked_json_files = [
        RESULTS_DIR / "p1_results.json",
        RESULTS_DIR / "p2_results.json",
        RESULTS_DIR / "p3_results.json",
        RESULTS_DIR / "p4_results.json",
        RESULTS_DIR / "crosscheck_results.json",
        RESULTS_DIR / "figure_font_audit.json",
        RESULTS_DIR / "summary_verdict.json",
        TRACK_DIR / "w39a_interface.json",
    ]
    prior_hashes: dict[str, str] = {}
    if check_mode:
        for p in tracked_json_files:
            if not p.exists():
                raise FileNotFoundError(f"--check requires existing output: {p.name}")
            prior_hashes[p.name] = hashlib.sha256(p.read_bytes()).hexdigest()

    p1 = run_pillar1()
    p2 = run_pillar2()
    p3 = run_pillar3()
    p4 = run_pillar4()
    xc = run_independent_crosscheck()
    fig_audit = generate_all_figures()

    evidence, verdict_res = _build_evidence_and_verdict(gate, p1, p2, p3, p4, xc, q_codes)
    summary = {
        "track": "W39-A",
        "evidence": evidence,
        "verdict_evaluation": verdict_res,
        "quarantine_exit_codes": q_codes,
        "figures_audit": fig_audit,
    }
    write_strict_json(RESULTS_DIR / "summary_verdict.json", summary)

    iface = _build_interface(gate, p1, p2, p3, p4, xc, fig_audit, verdict_res, q_codes)
    write_strict_json(TRACK_DIR / "w39a_interface.json", iface)

    if check_mode:
        mismatches: list[str] = []
        for p in tracked_json_files:
            new_h = hashlib.sha256(p.read_bytes()).hexdigest()
            if new_h != prior_hashes[p.name]:
                mismatches.append(f"{p.name}: prior={prior_hashes[p.name]} new={new_h}")
        if mismatches:
            raise AssertionError("Non-deterministic reproduction detected:\n" + "\n".join(mismatches))

    # Hygiene sweep across all JSON and source files in TRACK_DIR
    for fp in sorted(TRACK_DIR.rglob("*")):
        if fp.is_file() and fp.suffix in (".py", ".json", ".lean", ".md"):
            txt = fp.read_text(encoding="utf-8")
            if HOME_LEAK_TOKEN in txt:
                raise AssertionError(f"Home-path leak detected in {fp.relative_to(TRACK_DIR)}")
            if BANNED_ACRONYM in txt.lower():
                raise AssertionError(f"Banned 3-letter runner acronym detected in {fp.relative_to(TRACK_DIR)}")

    # Validate strict JSON serialization cleanly
    dumps_strict(summary)
    dumps_strict(iface)
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 39 Track W39-A reproduction runner")
    parser.add_argument("--check", action="store_true", help="Verify exact deterministic reproduction")
    args = parser.parse_args()
    summary = run_all(check_mode=args.check)
    v = summary["verdict_evaluation"]
    print(f"W39-A reproduce ({'--check' if args.check else 'build'}) OK")
    print(f"  verdict          = {v['verdict']}")
    print(f"  integrity_passed = {v['integrity_passed']}")
    print(f"  obstructions     = {v['obstruction_reasons']}")
    print(f"  open_gaps        = {v['open_gaps']}")
    if not v["integrity_passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
