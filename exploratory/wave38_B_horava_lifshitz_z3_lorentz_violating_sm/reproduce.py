"""Deterministic master runner and --check verifier for Wave 38 Track W38-B."""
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
from p1_projectable_and_khronometric import run_pillar1
from p2_sm48_percolation_and_rg import run_pillar2
from p3_weyl_z3_vac_energy_a5 import run_pillar3
from p4_wave25_and_lean import run_pillar4
from strict_json import dumps_strict, sha256_file, write_strict_json
from verdict import evaluate_verdict, load_design_gate

TRACK_DIR = Path(__file__).resolve().parent
REPO_ROOT = TRACK_DIR.parents[1]
RESULTS_DIR = TRACK_DIR / "results"


def _check_quarantine_ancestors(quarantined: list[str]) -> dict[str, int]:
    """Verify git merge-base --is-ancestor <sha> HEAD exits with code 1 for every quarantined commit."""
    out: dict[str, int] = {}
    for sha in quarantined:
        proc = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        out[sha] = proc.returncode
    return out


def _build_interface_and_verdict(
    gate: dict[str, Any],
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    cc: dict[str, Any],
    quarantine_codes: dict[str, int],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Evaluate frozen verdict.py and assemble w38b_interface.json."""
    quarantine_ok = all(code == 1 for code in quarantine_codes.values()) and len(quarantine_codes) == 3

    evidence: dict[str, Any] = {
        "governance": {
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
            "quarantine_all_non_ancestors": quarantine_ok,
        },
        "pillar1": p1["verdict_inputs"],
        "pillar2": p2["verdict_inputs"],
        "pillar3": p3["verdict_inputs"],
        "pillar4": {
            "wave25_all_5_sha256_and_fractions_verified": p4["wave25_replay"][
                "wave25_all_5_sha256_and_fractions_verified"
            ],
            "crosscheck_zero_local_imports_and_pass": cc["crosscheck_zero_local_imports_and_pass"],
            "lean_pure_init_verified": p4["lean_certificate"]["lean_pure_init_verified"],
            "lean_theorem_count": p4["lean_certificate"]["theorem_count"],
            "lean_live_mutations_rejected": p4["lean_certificate"]["live_mutations_rejected"],
            "lean_warnings": p4["lean_certificate"]["warning_count"],
            "lean_forbidden_tokens": p4["lean_certificate"]["forbidden_token_count"],
        },
    }

    verdict_result = evaluate_verdict(evidence, gate=gate)

    summary_verdict = {
        "schema_version": "w38b-summary-verdict-v1",
        "track": gate["track"],
        "verdict": verdict_result["verdict"],
        "integrity_passed": verdict_result["integrity_passed"],
        "integrity_failures": verdict_result["integrity_failures"],
        "obstruction_reasons": verdict_result["obstruction_reasons"],
        "open_gaps": verdict_result["open_gaps"],
        "quarantine_exit_codes": quarantine_codes,
        "evidence": evidence,
    }

    rg_mp = p2["sm48_speed_rg"]["rg_runs"]["M_UV_MP_2p44e18_GeV"]
    interface_doc = {
        "schema_version": "w38b-interface-v1",
        "track": gate["track"],
        "title": gate["title"],
        "branch": gate["branch"],
        "baseline_commit": gate["baseline_commit"],
        "verdict": verdict_result["verdict"],
        "obstruction_reasons": verdict_result["obstruction_reasons"],
        "open_construction_gaps": verdict_result["open_gaps"],
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "link1_global_verdict": "LINK1-CONDITIONAL",
            "link1_full_pass": False,
            "link3_full_pass": False,
            "link4_day0_pass": False,
            "gate5_credit": "OPEN",
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "quarantine_exit_codes": quarantine_codes,
            "excluded_refuted_commits": gate["governance"]["excluded_refuted_commits"],
            "unaudited_candidate_tags": gate["governance"]["unaudited_candidate_tags"],
            "single_threaded_cpu_only": True,
            "distinct_paper1_paper2_regulators_preserved": True,
        },
        "highlights": {
            "p1_bks_us_threshold_exact": "3/2",
            "p1_bks_fpA_theta1": p1["projectable"]["barvinsky_fpA_verification"]["theta_1_computed"],
            "p1_bks_fpA_kI": p1["projectable"]["barvinsky_fpA_verification"]["k_I_computed"],
            "p1_bks_fpB_theta1": p1["projectable"]["barvinsky_fpB_verification"]["theta_1_computed"],
            "p1_bks_fpB_kII": p1["projectable"]["barvinsky_fpB_verification"]["k_II_computed"],
            "p1_projectable_Lambda_p_upper_eV": p1["projectable"]["ir_strong_coupling_collapse_1007_3503"][
                "Lambda_p_upper_eV"
            ],
            "p1_khronometric_bbn_gamma_max_exact": "2/21",
            "p1_khronometric_max_M_sc_post_gw170817_GeV": p1["khronometric"][
                "global_max_M_sc_post_gw170817_GeV"
            ],
            "p1_khronometric_max_M_sc_alpha_eq_2beta_GeV": p1["khronometric"][
                "global_max_M_sc_alpha_eq_2beta_GeV"
            ],
            "p1_crab_universal_M_LV_GeV": p1["khronometric"]["crab_nebula_universal_M_LV_GeV"],
            "p2_nonproj_shift_quad_div_at_MP": p2["radiative_percolation"]["nonproj_quad_div_at_MP_1010_5249"],
            "p2_proj_shift_quad_div_at_MP": p2["radiative_percolation"]["proj_quad_div_at_MP_1805_10299"],
            "p2_optimistic_Mstar_max_qgamma_1e23_GeV": p2["radiative_percolation"][
                "optimistic_log_suppressed_M_star_ceilings"
            ]["sme_qgamma_1e_23"]["M_star_max_PS_eq59_log_GeV"],
            "p2_qcd_nf6_speed_exponent_exact": "68/63",
            "p2_sm48_rg_max_dex_suppression_MP_to_mZ": rg_mp["max_dex_suppression_across_all_pairs"],
            "p2_sm48_option1_qgamma_overshoot_dex": rg_mp["option1_qgamma_overshoot_dex_vs_1e_23"],
            "p2_sm48_option1_egamma_overshoot_dex_1e20": rg_mp["option1_egamma_overshoot_dex_vs_1e_20"],
            "p3_sm48_chiral_anomalies_preserved_at_odd_z3": p3["chiral_fermions_z3"][
                "chiral_sm48_anomalies_preserved_at_odd_z3"
            ],
            "p3_str_a0_sm48_plus_HL": p3["vacuum_energy_cc_vise"]["supertrace_a0"]["str_a0_SM48_plus_HL"],
            "p3_ew_tree_overshoot_dex": p3["vacuum_energy_cc_vise"]["ir_phase_transition_cc_vise"][
                "ew_overshoot_dex"
            ],
            "p3_qcd_bag_overshoot_dex": p3["vacuum_energy_cc_vise"]["ir_phase_transition_cc_vise"][
                "qcd_overshoot_dex"
            ],
            "p3_vg_at_k_eq_Mstar": p3["a5_dispersion_audit"]["v_group_at_k_eq_Mstar"],
            "p4_wave25_5_of_5_sha256_and_fractions_verified": p4["wave25_replay"][
                "wave25_all_5_sha256_and_fractions_verified"
            ],
            "p4_crosscheck_passed": cc["crosscheck_zero_local_imports_and_pass"],
            "p4_lean_theorems": p4["lean_certificate"]["theorem_count"],
            "p4_lean_live_mutations_rejected": p4["lean_certificate"]["live_mutations_rejected"],
        },
    }
    return summary_verdict, interface_doc


def run_all(check_mode: bool = False) -> dict[str, Any]:
    """Run full deterministic W38-B pipeline or check byte-for-byte parity against committed outputs."""
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    gate = load_design_gate()
    quarantine_codes = _check_quarantine_ancestors(gate["quarantined_commits"])

    p1 = run_pillar1()
    p2 = run_pillar2()
    p3 = run_pillar3()
    p4 = run_pillar4()

    json_targets: list[tuple[Path, dict[str, Any]]] = [
        (RESULTS_DIR / "p1_results.json", p1),
        (RESULTS_DIR / "p2_results.json", p2),
        (RESULTS_DIR / "p3_results.json", p3),
        (RESULTS_DIR / "p4_results.json", p4),
    ]

    if check_mode:
        for path, payload in json_targets:
            expected_bytes = dumps_strict(payload).encode("utf-8")
            actual_bytes = path.read_bytes()
            if expected_bytes != actual_bytes:
                raise RuntimeError(f"Determinism mismatch in {path.name}")
    else:
        for path, payload in json_targets:
            write_strict_json(path, payload)

    cc = run_independent_crosscheck()
    summary_verdict, interface_doc = _build_interface_and_verdict(
        gate, p1, p2, p3, p4, cc, quarantine_codes
    )

    late_targets: list[tuple[Path, dict[str, Any]]] = [
        (RESULTS_DIR / "crosscheck_results.json", cc),
        (RESULTS_DIR / "summary_verdict.json", summary_verdict),
        (TRACK_DIR / "w38b_interface.json", interface_doc),
    ]

    if check_mode:
        for path, payload in late_targets:
            expected_bytes = dumps_strict(payload).encode("utf-8")
            actual_bytes = path.read_bytes()
            if expected_bytes != actual_bytes:
                raise RuntimeError(f"Determinism mismatch in {path.name}")
        fig_audit = json.loads((RESULTS_DIR / "figure_font_audit.json").read_text(encoding="utf-8"))
        if not fig_audit["all_figures_arial_only_embedded"]:
            raise RuntimeError("Figure font audit did not pass Arial-only check")
        for fname, expected_sha in fig_audit["files"].items():
            actual_sha = sha256_file(TRACK_DIR / "figures" / fname)
            if actual_sha != expected_sha:
                raise RuntimeError(f"Figure SHA-256 mismatch for {fname}")
    else:
        for path, payload in late_targets:
            write_strict_json(path, payload)
        fig_audit = generate_all_figures()

    return {
        "check_mode": check_mode,
        "verdict": summary_verdict["verdict"],
        "integrity_passed": summary_verdict["integrity_passed"],
        "crosscheck_passed": cc["crosscheck_zero_local_imports_and_pass"],
        "lean_verified": p4["lean_certificate"]["lean_pure_init_verified"],
        "figures_arial_only": fig_audit["all_figures_arial_only_embedded"],
        "sha256_manifest": {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p, _ in (json_targets + late_targets)
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 38 Track W38-B deterministic runner")
    parser.add_argument("--check", action="store_true", help="Verify deterministic byte parity against existing outputs")
    args = parser.parse_args()
    out = run_all(check_mode=args.check)
    print(json.dumps(out, indent=2, sort_keys=True, allow_nan=False))
    if not (out["integrity_passed"] and out["crosscheck_passed"] and out["lean_verified"] and out["figures_arial_only"]):
        sys.exit(1)


if __name__ == "__main__":
    main()
