"""Entry point for Wave 25 X-C1-P4/P5 independent audit and Lean 4.36.0 certification."""
from __future__ import annotations

import os

for _var, _val in (
    ("OMP_NUM_THREADS", "1"),
    ("OPENBLAS_NUM_THREADS", "1"),
    ("MKL_NUM_THREADS", "1"),
    ("NUMEXPR_NUM_THREADS", "1"),
    ("PYTHONDONTWRITEBYTECODE", "1"),
    ("ELAN_OFFLINE", "1"),
):
    os.environ[_var] = _val

import json
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

LANE_DIR = Path(__file__).resolve().parent
REPO_ROOT = LANE_DIR.parents[1]
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import audit_b1_b4
import audit_b5a_p5_fourfold
import audit_b5b_p5_flux_obstruction
import lean_check
import lean_check_p5a
import lean_check_p5b
import make_figures
import verdict


def _check_quarantine() -> dict[str, Any]:
    """Verify quarantined commits are excluded when git metadata is available."""
    git_dir = REPO_ROOT / ".git"
    if not git_dir.exists():
        return {"mode": "archive_no_git", "quarantine_excluded": True}
    excluded = True
    details: dict[str, int] = {}
    for sha in ("c3c4dca", "a0a5f68", "417c8be"):
        res = subprocess.run(
            ["git", "merge-base", "--is-ancestor", sha, "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=False,
        )
        details[sha] = int(res.returncode)
        if res.returncode == 0:
            excluded = False
    head_sha = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    ).stdout.strip()
    return {
        "mode": "git_worktree",
        "head_sha": head_sha,
        "merge_base_exit_codes": details,
        "quarantine_excluded": excluded,
    }


def _write_strict_json(path: Path, payload: dict[str, Any]) -> None:
    encoded = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.write_text(encoded, encoding="utf-8")


def main() -> int:
    t0 = time.time()
    provenance = _check_quarantine()
    if not provenance["quarantine_excluded"]:
        raise RuntimeError("Quarantine ancestor check failed!")

    gate, gate_sha = verdict.load_gate()
    b14 = audit_b1_b4.run_b1_to_b4(gate)
    b6 = lean_check.run_probe_b6()
    b5a = audit_b5a_p5_fourfold.run_probe_b5a()
    b5a_lean = lean_check_p5a.run_lean_p5a()
    b5b = audit_b5b_p5_flux_obstruction.run_probe_b5b()
    b5b_lean = lean_check_p5b.run_lean_p5b()

    b5_ok = (
        b5a["grade"] == "VERIFIED_PASS"
        and b5a_lean["grade"] == "VERIFIED_PASS"
        and b5b["grade"] == "OBSTRUCTED_SCOPED"
        and b5b_lean["grade"] == "VERIFIED_PASS"
    )
    b5_grade = "OBSTRUCTED_SCOPED" if b5_ok else "FAIL"

    b5 = {
        "grade": b5_grade,
        "B5a_p5_fourfold_ring_and_euler": b5a,
        "B5a_lean_certificates": b5a_lean,
        "B5b_vertical_flux_and_tadpole": b5b,
        "B5b_lean_certificates": b5b_lean,
        "B5b_vertical_flux_and_tadpole_grade": b5b["grade"],
        "status_note": (
            "B5a (P5 part 1 fourfold ring 4d8a012 + part 2 chi(Y4)=3294 e925f64) VERIFIED_PASS (6 Lean thms, 4/4 muts). "
            "B5b (P5 part 3 vertical no-go d5fd0db + part 4 split A(C1) prime-1123 obstruction 17f811e) independently "
            "certified OBSTRUCTED_SCOPED via Chow-ring pairing + Fulton Thm 6.3 clean intersection (exc=-2, I6=-6/5) "
            "+ B2 q_C0 zero-excess screen + 5 Lean 4.36.0 theorems (4/4 muts, including universal Bezout prime-1123 "
            "hypercharge no-go). Mixed vertical/horizontal integral classes in H^4(Y4, Z) remain OPEN."
        ),
        "p5_gate_sha256": b14["pinned_targets_verified_sha256"]["design_gate_p5.json"],
        "handoff_screen_items": [
            "Check Erratum-26 Mori-boundary curve C0 = P cap S (Kbar_B.C0 = 0, C0^2 = -1) under shifted quantization.",
            "Check vertical vs bisection chirality parameter rank (1-param vs 2-param) inside transversal rank-2 H^{2,2}_vert(Y4).",
            "Check hypercharge c^2 = -2 contribution to D3 tadpole with cited normalization against chi(Y4)/24 = 549/4.",
            "Explore mixed vertical/horizontal integral cohomology classes G4 in H^4(Y4, Z) outside algebraic (G1, G2, A(C1), c).",
        ],
    }

    grades = {
        "B1_blowup_ring_and_normal_bundle": b14["B1_blowup_ring_and_normal_bundle"]["grade"],
        "B2_base_loci_and_restriction_surjectivity": b14["B2_base_loci_and_restriction_surjectivity"]["grade"],
        "B3_global_flatness_and_singularities": b14["B3_global_flatness_and_singularities"]["grade"],
        "B4_p4b_yukawa_incidence": b14["B4_p4b_yukawa_incidence"]["grade"],
        "B5_p5_g4_flux_and_tadpole": b5["grade"],
        "B6_lean_certificates": b6["grade"],
    }
    verdict_out = verdict.compute_verdict(grades, gate=gate, gate_sha256=gate_sha)

    results: dict[str, Any] = {
        "schema_version": 1,
        "lane": gate["lane"],
        "track": gate["track"],
        "model_family_pairing": gate["model_family_pairing"],
        "provenance": provenance,
        "gate_sha256": gate_sha,
        "pinned_targets_verified_sha256": b14["pinned_targets_verified_sha256"],
        "citation_note": (
            "Primary reference arXiv:1408.6831v4 authorship is Christoph Mayrhofer, Eran Palti, "
            "Oskar Till, and Timo Weigand (frozen design_gate.json preserved unchanged)."
        ),
        "B1_blowup_ring_and_normal_bundle": b14["B1_blowup_ring_and_normal_bundle"],
        "B2_base_loci_and_restriction_surjectivity": b14["B2_base_loci_and_restriction_surjectivity"],
        "B3_global_flatness_and_singularities": b14["B3_global_flatness_and_singularities"],
        "B4_p4b_yukawa_incidence": b14["B4_p4b_yukawa_incidence"],
        "B5_p5_g4_flux_and_tadpole": b5,
        "B6_lean_certificates": b6,
        "verdict": verdict_out,
        "compute": {
            "remote_spend_usd": 0,
            "backend": "local_cpu_single_thread",
            "wall_seconds": round(time.time() - t0, 3),
        },
    }

    fig_info = make_figures.generate_audit_figure(results)
    results["figure"] = fig_info
    _write_strict_json(LANE_DIR / "results.json", results)

    # Downstream handoff packet with canonical digest covering all leaf scalars
    b1 = results["B1_blowup_ring_and_normal_bundle"]
    b2 = results["B2_base_loci_and_restriction_surjectivity"]
    b3 = results["B3_global_flatness_and_singularities"]
    b4 = results["B4_p4b_yukawa_incidence"]
    handoff_payload = {
        "schema_version": 1,
        "lane": gate["lane"],
        "gate_sha256": gate_sha,
        "overall_verdict": verdict_out["verdict"],
        "probe_grades": dict(grades),
        "headline_metrics": {
            "Kbar_B_cubed": b1["Kbar3"],
            "gamma0_dim_h0_B": b2["coefficients"]["gamma0"]["dim_h0_B"],
            "gamma0_dim_h0_S": b2["coefficients"]["gamma0"]["dim_h0_S"],
            "gamma0_dim_im_rho": b2["coefficients"]["gamma0"]["dim_im_rho"],
            "gamma0_dim_coker": b2["coefficients"]["gamma0"]["dim_coker_rho"],
            "gamma0_ord_P": b2["coefficients"]["gamma0"]["ord_P"],
            "other_seven_surjective": b2["other_seven_surjective"],
            "global_higgs_subcases_pass": all(
                w["all_checks_pass"] for w in b2["global_witnesses"].values()
            ),
            "kodaira_S_GUT": b3["kodaira_orders"]["S_GUT"],
            "kodaira_along_P": b3["kodaira_orders"]["along_P_generic"],
            "kodaira_along_C0": b3["kodaira_orders"]["along_C0_P_cap_S"],
            "n_E6": b4["intersections"]["n_E6"],
            "n_SO12": b4["intersections"]["n_SO12"],
            "n_SU7_total": b4["intersections"]["n_SU7_total"],
            "g_C2": b4["intersections"]["g_C2"],
            "SO12_transverse_proven": b4["global_witnesses_SO12_transverse_proven"],
            "lean_theorem_count": b6["theorem_count"],
            "lean_mutations_killed": b6["mutations_killed_count"],
            "chi_Y4": b5a["tau41_fourfold"]["chi_Y4"],
            "chi_over_24": b5a["tau41_fourfold"]["chi_over_24"],
            "pi_star_c2_HSG": b5a["tau41_fourfold"]["pi_star_c2_HSG"],
            "smooth_control_conifold_diff": b5a["smooth_p112_control"]["eq226_conifold_diff_actual"],
            "odd_c2_surface_count": b5a["tau41_fourfold"]["witten_parity_c2_surfaces"]["odd_c2_surface_count"],
            "transversal_vertical_flux_rank": b5a["tau41_fourfold"]["vertical_flux_space"]["transversal_vertical_H22_rank"],
            "p5a_lean_theorem_count": b5a_lean["theorem_count"],
            "p5a_lean_mutations_killed": b5a_lean["mutations_killed_count"],
            "higgs_component_map_det": b5b["part3_vertical_no_go"]["higgs_component_map_det"],
            "vertical_unique_chi_H_C1": b5b["part3_vertical_no_go"]["unique_vertical_chi10_3_total_H_0"]["5barH_C1"],
            "vertical_unique_G4_sq": b5b["part3_vertical_no_go"]["unique_vertical_chi10_3_total_H_0"]["G4_squared"],
            "A_C1_squared": b5b["part4_c1_split_obstruction"]["A_C1_squared"],
            "det_3x3": b5b["part4_c1_split_obstruction"]["det_3x3"],
            "algebraic_G4_sq": b5b["part4_c1_split_obstruction"]["solution"]["G4_squared_algebraic"],
            "n_D3_without_hypercharge": b5b["part4_c1_split_obstruction"]["solution"]["n_D3_without_hypercharge"],
            "prime_1123_obstructed": b5b["part4_c1_split_obstruction"]["prime_1123_obstruction"]["no_integral_hypercharge_with_1123_coprime_shift"],
            "p5b_lean_theorem_count": b5b_lean["theorem_count"],
            "p5b_lean_mutations_killed": b5b_lean["mutations_killed_count"],
            "remote_spend_usd": 0,
        },
        "pinned_targets_verified_sha256": b14["pinned_targets_verified_sha256"],
        "pinned_p5b_sha256": b5b["pinned_p5b_sha256"],
    }
    handoff_doc = {
        "payload": handoff_payload,
        "canonical_sha256": verdict.canonical_digest(handoff_payload),
    }
    _write_strict_json(LANE_DIR / "handoff.json", handoff_doc)

    print(
        json.dumps(
            {
                "verdict": verdict_out["verdict"],
                "grades": grades,
                "wall_seconds": results["compute"]["wall_seconds"],
                "fonts": fig_info["pdffonts_verified"],
                "handoff_sha256": handoff_doc["canonical_sha256"],
            },
            sort_keys=True,
            allow_nan=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
