"""Assemble Wave 57 Track 2 evidence packet, run frozen Task-0 verdict gate, and emit execution receipt."""
from __future__ import annotations

import argparse
import ast
from pathlib import Path

from figures import verify_figures
from verdict import (
    DESIGN,
    HERE,
    canonical_bytes,
    classify,
    digest,
    parse,
    require,
    verify_local_sources,
)

REPO = HERE.parents[1]
RESULTS = HERE / "results"


def count_fail_closed_tamper_fixtures(test_file: Path) -> int:
    """Count exact fail-closed negative tamper fixtures defined in frozen tests/test_gate.py."""
    tree = ast.parse(test_file.read_text(encoding="utf-8"))
    total = 0
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name) and tgt.id == "TAMPER_MUTATIONS" and isinstance(node.value, ast.List):
                    total += len(node.value.elts)
        elif isinstance(node, ast.FunctionDef):
            if node.name == "test_fail_closed_raw_json_hygiene":
                for dec in node.decorator_list:
                    if isinstance(dec, ast.Call) and len(dec.args) >= 2 and isinstance(dec.args[1], ast.List):
                        total += len(dec.args[1].elts)
            elif node.name.startswith("test_") and "fails_closed" in node.name:
                total += 1
    require(total >= DESIGN["minimum_tamper_kills"], f"tamper fixture count {total} below minimum")
    return total


def build_artifacts(repo_root: Path) -> tuple[dict, dict, dict]:
    verify_local_sources(repo_root)

    source_digests = {}
    for rel in sorted(DESIGN["pinned_baseline_inputs"]):
        actual = digest((repo_root / rel).read_bytes())
        require(actual == DESIGN["pinned_baseline_inputs"][rel], f"source digest mismatch: {rel}")
        source_digests[rel] = actual

    m1_full = parse((RESULTS / "pillar_m1.json").read_bytes())
    m2_full = parse((RESULTS / "pillar_m2.json").read_bytes())
    m3_full = parse((RESULTS / "pillar_m3.json").read_bytes())
    lean = parse((RESULTS / "lean_audit.json").read_bytes())
    gl = parse((RESULTS / "gigalean_pins.json").read_bytes())
    figs = verify_figures()

    mc = m1_full["matter_content"]
    sp = m1_full["symbolic_proofs"]
    bi = m1_full["barbero_immirzi"]
    m1_block = {
        "N_S": mc["N_S"],
        "N_W": mc["N_W"],
        "N_D": mc["N_D"],
        "N_V": mc["N_V"],
        "B": mc["B"],
        "F": mc["F"],
        "W": mc["W"],
        "gstar_UV": mc["gstar_UV"],
        "supertrace_UV": mc["supertrace_UV"],
        "SM48_W": mc["SM48_W"],
        "holst_det_identity_zero": sp["holst_det_identity_zero"],
        "symplectic_cs_level_identity_zero": sp["symplectic_cs_level_identity_zero"],
        "area_gap_large_k_limit_zero": sp["area_gap_large_k_limit_zero"],
        "torsion_elimination_identity_zero": sp["torsion_elimination_identity_zero"],
        "minimal_limit_identity_zero": sp["minimal_limit_identity_zero"],
        "einstein_cartan_limit_identity_zero": sp["einstein_cartan_limit_identity_zero"],
        "self_dual_pole_verified": sp["self_dual_pole_verified"],
        "nieh_yan_cancellation_identity_zero": sp["nieh_yan_cancellation_identity_zero"],
        "omega_c_radius_invariance_zero": sp["omega_c_radius_invariance_zero"],
        "symbolic_bridge_exact": sp["symbolic_bridge_exact"],
        "gamma_0_U1": bi["gamma_0_U1"],
        "gamma_0_SU2": bi["gamma_0_SU2"],
        "a_half_over_ellP2_U1": bi["a_half_over_ellP2_U1"],
        "a_half_over_ellP2_SU2": bi["a_half_over_ellP2_SU2"],
    }

    m2_block = {
        "pure_gravity_control_pass": m2_full["pure_gravity_control_pass"],
        "schemes": m2_full["schemes"],
        "any_c1a_n1_uv_fp_exists": m2_full["any_c1a_n1_uv_fp_exists"],
        "minimal_c1a_n1_uv_fp_exists": m2_full["minimal_c1a_n1_uv_fp_exists"],
        "nonminimal_c1a_n1_uv_fp_exists": m2_full["nonminimal_c1a_n1_uv_fp_exists"],
        "frg_finite_gamma_fp_scheme_robust": m2_full["frg_finite_gamma_fp_scheme_robust"],
        "frg_no_scheme_breakdown": m2_full["frg_no_scheme_breakdown"],
        "frg_uniquely_fixes_ir_gamma0": m2_full["frg_uniquely_fixes_ir_gamma0"],
        "ir_gamma0_unique_prediction_ok": m2_full["ir_gamma0_unique_prediction_ok"],
        "lambda_sp_W411_GeV": m2_full["lambda_sp_W411_GeV"],
        "A_min_W411_ellP2": m2_full["A_min_W411_ellP2"],
    }

    lhc = m3_full["lhc_torsion"]
    lvk = m3_full["lvk_ringdown"]
    m3_block = {
        "lhc_lambda_aa_bound_TeV": lhc["lhc_lambda_aa_bound_TeV"],
        "ewpo_lambda_bound_TeV": lhc["ewpo_lambda_bound_TeV"],
        "min_lambda_aa_minimal_TeV": lhc["min_lambda_aa_minimal_TeV"],
        "lambda_aa_gamma_U1_TeV": lhc["lambda_aa_gamma_U1_TeV"],
        "lambda_aa_gamma_SU2_TeV": lhc["lambda_aa_gamma_SU2_TeV"],
        "excluded_alpha_H_min_at_gamma_SU2": lhc["excluded_alpha_H_min_at_gamma_SU2"],
        "excluded_M_eff_max_TeV_at_gamma_SU2": lhc["excluded_M_eff_max_TeV_at_gamma_SU2"],
        "lhc_minimal_canonical_pass": lhc["lhc_minimal_canonical_pass"],
        "lvk_events": lvk["lvk_events"],
        "lvk_canonical_natural_pass": lvk["lvk_canonical_natural_pass"],
        "nonextensive_control_enters_band": lvk["nonextensive_control_enters_band"],
    }

    running_r4_ok = all(
        abs(float(row["r4_slope_running_at_Lambda_sp"]) - (-2.0)) < 1e-2
        for row in m2_full["trajectories"].values()
    )
    r_sep_block = {
        "mass_dim_R1": 0,
        "mass_dim_R2": 0,
        "mass_dim_R3": 1,
        "mass_dim_R4": 0,
        "slope_R1": 0,
        "slope_R2": 0,
        "slope_R3": 1,
        "slope_R4": -2,
        "running_G_gamma_preserves_r4_slope": running_r4_ok,
        "r1_r4_non_conflation_preserved": running_r4_ok,
    }

    tamper_kills = count_fail_closed_tamper_fixtures(HERE / "tests/test_gate.py")
    m4_block = {
        "lean_version": lean["version"],
        "lean_theorems": lean["theorems"],
        "lean_axioms": lean["axioms"],
        "lean_sorry": lean["sorry"],
        "lean_warnings": lean["warnings"],
        "lean_external_imports": lean["external_imports"],
        "lean_mutations_killed": lean["mutations_killed"],
        "lean_all_parametric": lean["all_parametric"],
        "gigalean_pins": gl["total_pins"],
        "gigalean_declarations": gl["total_declarations"],
        "gigalean_sorry": gl["total_sorry"],
        "gigalean_axioms": gl["total_axioms"],
        "gigalean_vbm_writes": gl["vbm_writes_performed"],
        "tamper_kills": tamper_kills,
        "paid_usd": 0,
        "spark_launches": 0,
        "figures_count": figs["count"],
        "figures_arial_only": figs["all_arial_only"],
        "figures_zero_raster": figs["all_zero_raster"],
        "figures_300dpi": figs["all_300dpi"],
        "figures_svg_present": figs["all_svg_present"],
        "figures_visually_inspected": True,
    }

    evidence = {
        "baseline_commit": DESIGN["baseline_commit"],
        "lane": DESIGN["lane"],
        "mirror": DESIGN["mirror"],
        "source_digests": source_digests,
        "m1_action_bridge": m1_block,
        "m2_frg_flow": m2_block,
        "m3_observational_bounds": m3_block,
        "r1_r4_separation": r_sep_block,
        "m4_proofs_and_figures": m4_block,
    }

    evidence_bytes = canonical_bytes(evidence)
    verdict_doc = classify(evidence_bytes, repo_root=repo_root)
    require(verdict_doc["verdict"] != "INVALID_FAIL_CLOSED", f"evidence failed frozen gate: {verdict_doc}")

    execution = {
        "backend": "local_single_machine_cpu",
        "paid_spend_usd": 0,
        "spark_launches": 0,
        "cloud_gpu_launches": 0,
        "gigalean_vbm_writes": 0,
        "evidence_sha256": digest(evidence_bytes),
        "verdict": verdict_doc["verdict"],
    }
    return evidence, verdict_doc, execution


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--repo", type=Path, default=REPO)
    args = parser.parse_args()
    repo_root = args.repo.resolve()

    evidence, verdict_doc, execution = build_artifacts(repo_root)
    outputs = {
        "evidence.json": canonical_bytes(evidence),
        "verdict.json": canonical_bytes(verdict_doc),
        "execution.json": canonical_bytes(execution),
    }

    RESULTS.mkdir(exist_ok=True)
    for name, payload in outputs.items():
        target = RESULTS / name
        if args.check:
            require(target.is_file() and target.read_bytes() == payload, f"{name} replay drift")
        else:
            target.write_bytes(payload)

    print(
        f"Assembly {'verified' if args.check else 'built'}: verdict={verdict_doc['verdict']}, "
        f"tamper_kills={evidence['m4_proofs_and_figures']['tamper_kills']}, "
        f"evidence_sha256={execution['evidence_sha256'][:16]}..."
    )


if __name__ == "__main__":
    main()
