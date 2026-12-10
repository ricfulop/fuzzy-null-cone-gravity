"""Assemble complete Wave 53 Track 2A audit summary, evidence, and frozen verdict classification."""
import json
import math
from pathlib import Path

from verdict import DESIGN, classify

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RESULTS = HERE / "results"
TARGET_RESULTS = REPO / "exploratory/wave53_b3_1loop_eikonal_a13/results"


def _load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def build():
    p1 = _load(RESULTS / "probe1.json")
    p2_cuts = _load(RESULTS / "probe2_cuts.json")
    p2_unres = _load(RESULTS / "probe2_unresolved.json")
    p2_ang = _load(RESULTS / "probe2_angular.json")
    p3_shap = _load(RESULTS / "probe3_shapiro.json")
    p3_bump = _load(RESULTS / "probe3_bump_roots.json")
    p3_a13 = _load(RESULTS / "probe3_a13.json")
    p4_disk = _load(RESULTS / "probe4_disk.json")
    p5 = _load(RESULTS / "probe5.json")
    cf = _load(RESULTS / "counterfactuals.json")
    p108_sum = _load(TARGET_RESULTS / "summary.json")

    # Probe 2 aggregates
    rows = [a for pkt in p2_cuts for a in pkt["anchors"]]
    tol = 1e-6
    qual = [r for r in rows if r["resolution"] <= tol]
    norm_tol = math.log1p(1e-9)
    ref = next(r for r in rows if r["alpha"] == 1000.0 and abs(r["mass"] - math.sqrt(0.4)) < 1e-9 and r["b_over_rs"] == 1.0)
    conv_counts = {}
    fin8 = p2_unres["comparisons"]["10176_s64_to_20352_s64"]["anchors"]
    for conv in ("planar_s_exponent", "symmetric_exponent", "symmetric_prefactor", "optical_gram_control", "inherited_w50"):
        elig = [r for r in qual if r["conventions"][conv]["upper"] is not None and (conv != "planar_s_exponent" or r["all_resolution"] <= tol)]
        neg_212 = sum(r["conventions"][conv]["upper"] < 0 for r in elig)
        ex_212 = sum(r["conventions"][conv]["log_norm_squared"] > norm_tol for r in elig)
        neg_8 = sum(r["conventions"][conv]["upper"] < 0 for r in fin8)
        ex_8 = sum(r["conventions"][conv]["log_norm_squared"] > norm_tol for r in fin8)
        conv_counts[conv] = {
            "neg_delays_212": neg_212,
            "neg_delays_220_refined": neg_212 + neg_8,
            "norm_excess_212": ex_212,
            "norm_excess_220_refined": ex_212 + ex_8,
            "ref_delay": ref["conventions"][conv]["delay"],
            "pr108_neg_delays_212": p108_sum["cuts"]["conventions"][conv]["negative_delays"],
            "pr108_norm_excess_212": p108_sum["cuts"]["conventions"][conv]["positive_log_norms"],
        }

    ang_rows = [dict(alpha=pkt["alpha"], **r) for pkt in p2_ang for r in pkt["partial_waves"]]
    ang_deficits = sum(r["toy_minus_cut_min_eigenvalue"] + r["difference_error"] < 0 for r in ang_rows)
    ang_worst = min(ang_rows, key=lambda r: r["toy_minus_cut_min_eigenvalue"] + r["difference_error"])
    neg_im_delta0 = sum(r["tree_im_min_signed"] < -1e-12 for r in qual)
    neg_im_aj = sum(r["tree_im_min_eigenvalue"] < -1e-12 for r in ang_rows)
    pos_im_aj = sum(r["tree_im_max_eigenvalue"] > 1e-12 for r in ang_rows)

    # Probe 3 aggregates
    tot_cells = sum(m["mass_cells"] for pkt in p3_shap for m in pkt["per_mu"])
    full_neg = sum(m["full_neg_cells"] for pkt in p3_shap for m in pkt["per_mu"])
    sub_neg = sum(m["sub_neg_cells"] for pkt in p3_shap for m in pkt["per_mu"])
    low_cross = p3_bump["lowest_crossing"]
    a21_row = next(r for r in p3_a13["audit_alpha_rows"] if abs(r["alpha"] - 21.895133042182355) < 1e-6)
    a1000_row = next(r for r in p3_a13["audit_alpha_rows"] if abs(r["alpha"] - 1000.5) < 1e-6)

    # Probe 4 aggregates
    by_e = {r["energy"]: r for r in p4_disk}
    sectors = ["hhhhh", "hhh_gg", "hhh_psipsi", "hh_g_psipsi", "hh_g_psipsi_central_fermion"]
    d_p108 = _load(TARGET_RESULTS / "disk.json")
    p108_disk_by_e = {r["energy"]: r for r in d_p108}
    vs_pr108_max = {}
    for e in (64, 100, 250, 625):
        r = by_e[e]
        p = p108_disk_by_e[e]
        vs_pr108_max[str(e)] = {
            "real_rel_diff": max(abs(complex(*r["contours"]["real"]["amplitudes"][s]) / complex(*p["contours"]["real"]["amplitudes"][s]) - 1.0) for s in sectors),
            "displaced_015_rel_diff": max(abs(complex(*r["contours"]["displaced_015"]["amplitudes"][s]) / complex(*p["contours"]["source_contour"]["amplitudes"][s]) - 1.0) for s in sectors),
        }
    secants_625_1600 = {
        s: (by_e[1600]["contours"]["displaced_015"]["log_abs"][s] - by_e[625]["contours"]["displaced_015"]["log_abs"][s]) / math.log(1600.0 / 625.0)
        for s in sectors
    }
    overshoots_64_625 = sum(
        (by_e[e1]["contours"]["real"]["log_abs"][s] - by_e[e0]["contours"]["real"]["log_abs"][s]) / math.log(e1 / e0) >= 2.0
        for s in sectors
        for e0, e1 in ((64, 100), (100, 250), (250, 625))
    )

    # Check tolerances for decisive keys
    tols = DESIGN["tolerances"]
    cuts_match = (
        len(qual) == 212
        and all(v["neg_delays_212"] == v["pr108_neg_delays_212"] and v["norm_excess_212"] == v["pr108_norm_excess_212"] for v in conv_counts.values())
        and abs(math.exp(0.5 * ref["conventions"]["symmetric_prefactor"]["log_norm_squared"]) - 2493.018579816261) / 2493.018579816261 < tols["probe2_cuts_rel_tol"]
        and ang_deficits == 188
        and len(ang_rows) == 517
    )
    shapiro_match = (
        tot_cells == 27620
        and full_neg == 200
        and sub_neg == 25920
        and abs(low_cross["zero_mu_squared"] - 1.991875949753368e-6) / 1.991875949753368e-6 < tols["probe3_shapiro_crossing_rel_tol"]
    )
    a13_curve_match = (
        p3_a13["optical_curve_bracketed_all"]
        and p3_a13["optical_curve_endpoints"]["pinned_1000_5_rel_err"] < 1e-12
        and p3_a13["c2_mpmath_50dps_max_rel_diff_1_to_176"] < 1e-11
        and abs(p3_a13["optical_reference_crossings"]["Lambda_sp_411"][0] - 124.83060149686438) / 124.83060149686438 < 1e-8
        and abs(p3_a13["optical_reference_crossings"]["M_U"][0] - 453.4550865580281) / 453.4550865580281 < 1e-8
    )
    disk_match = (
        all(by_e[e]["worst_mesh_drift"] < tols["probe4_disk_mesh_tol"] for e in (64, 100, 250, 625, 1600))
        and all(by_e[e]["max_contour_difference"] < tols["probe4_disk_contour_rel_tol"] for e in (64, 100, 250, 625, 1600))
        and all(max(v.values()) < 1e-10 for v in vs_pr108_max.values())
        and overshoots_64_625 == 12
    )
    unres_resolved_cleanly = (
        p2_unres["comparisons"]["10176_s64_to_20352_s64"]["resolved_count_1e6"] == 8
        and p2_unres["comparisons"]["10176_s64_to_20352_s64"]["max_resolution"] < 1e-12
    )
    lean_and_receipts_ok = (
        p5["target_lean_audit"]["strict_compile_clean"]
        and p5["target_lean_audit"]["theorem_count"] == 36
        and p5["target_lean_audit"]["mutations_killed_count"] == 36
        and p5["target_lean_audit"]["axioms_empty_all"]
        and p1["clone_audit"]["non_diff_checks"]["manifest_hashes_ok"]
        and p1["clone_audit"]["non_diff_checks"]["mirror_parity_ok"]
        and p1["clone_audit"]["non_diff_checks"]["runs"] == 3
        and p1["clone_audit"]["non_diff_checks"]["payloads"] == 10
    )

    amendments = [
        "M1: Post-squash portability defect in exploratory/wave53_b3_1loop_eikonal_a13/reproduce.py:49-51 — git diff --name-only 5687dc29 HEAD fails at 72004ed0 with ValueError (182 files from PRs #105-#107 sit between 5687dc29 and 72004ed0), though git diff-tree 72004ed0 itself is strictly scoped (126/126 files).",
        "M2: Verifier and pin-check gaps — reproduce.py:68-84 checks upstream git show hashes rather than local phase_source/* files (5/6 local files differ from source_pins.json); verdict.py:31,36-37 accepts Python bool False as 0 (T06 promotes forged evidence to BOUNDARY3_RESOLVED) and raises unhandled TypeError on string drift (T07); summarize.py:163 hardcodes certified_tree_order_optical_obstruction=False (T15); offline reproduce.py accepts coordinated payload+receipt forgery (T14).",
        "M3: Off-by-one Horner bug in exploratory/wave53_b3_1loop_eikonal_a13/phase_source/w46_amp.py:199-205 — including c_0=0 before multiplying by eps yields 99.99%-99.9999% relative error on vm1_over_xyz across all 26 probes; tests/test_replay.py:98-110 repeats the identical bug, falsifying report.md:99's 6.46e-27 claim. Integrated A13 J=2 wave shift is bounded by 1.86e-12 to 7.52e-12 and optical-root shift by 1.24e-13 to 7.56e-12 (explaining PR #108's 5.81e-12 residual at alpha=1000.5 vs our exact 7.77e-16).",
        "M4: All 8 unresolved alpha=2.5 anchors resolve cleanly to 1.68e-14 at 10,176/20,352 nodes (s=64), proving the 1.885e-6 drift was spectral-order truncation (s=16->32; r-refinement 5088->10176 at s=32 is 1.05e-14) and updating 220-anchor negative-delay counts to 116/60/20/60/60 (prefactor norm excess 80).",
        "M5: A13 low-alpha level-cutoff truncation shows an algebraic tail beyond 2*ceil(alpha): at alpha=21.895133, shifts are 3.9385% (1n->2n), 1.2429% (2n->4n), 0.4884% (4n->8n), and 0.2070% (8n->16n), while shifts vanish (0.0000%) for alpha >= 124.83.",
        "M6: Higher-energy S=1600 disk probe (160 dps, -0.15i vs -0.20i diff 0.00 in float64) shows all 5 sectors decay cleanly below secant 2.0 on [625, 1600] (hhhhh=1.8003, hhh_gg=1.8176, hhh_psipsi=1.8262, hh_g_psipsi=1.3798, hh_g_psipsi_central_fermion=1.1567), establishing that the [250, 625] 2.017/2.031 overshoots are pre-asymptotic finite-energy transients.",
        "M7: Lean semantic coverage weakness — 25/36 PR #108 theorems are ground arithmetic constants (15) or trivial core identities (10); only 11/36 are substantive parametric theorems and none covers the w46_amp Horner loop or Hermitian matrix Gram PSD.",
    ]

    evidence = {
        "custody": {
            "base": "pass",
            "ancestry": "pass",
            "scope": "pass",
            "freeze": "pass",
            "independence": "pass",
        },
        "probes_completed": {
            "probe1": True,
            "probe2": True,
            "probe3": True,
            "probe4": True,
            "probe5": True,
        },
        "verification": {
            "probe1_custody_portability": "fail",
            "probe1_tamper_audit": "fail",
            "probe2_cuts_and_sewing": "pass" if cuts_match else "fail",
            "probe2_unresolved_anchors": "pass" if unres_resolved_cleanly else "fail",
            "probe2_tree_obstruction_audit": "pass" if (neg_im_delta0 == 0 and neg_im_aj == 0) else "fail",
            "probe3_shapiro_scan": "pass" if shapiro_match else "fail",
            "probe3_a13_mpmath_and_cutoff": "fail",
            "probe4_disk_tanhsinh_contours": "pass" if disk_match else "fail",
            "probe4_disk_s1600_probe": "pass" if all(v < 2.0 for v in secants_625_1600.values()) else "fail",
            "probe5_target_lean_replay": "pass" if lean_and_receipts_ok else "fail",
            "probe5_audit_lean_certificate": "pass" if (p5["audit_lean_certificate"]["theorem_count"] >= 20 and p5["audit_lean_certificate"]["mutations_killed_count"] == p5["audit_lean_certificate"]["theorem_count"]) else "fail",
            "probe5_gigalean_readonly": "pass" if (p5["gigalean_readonly"]["all_cross_references_resolved"] and p5["gigalean_readonly"]["vbm_writes_performed"] == 0) else "fail",
            "counterfactuals_f0_f123": "pass" if all(v == "BOUNDARY3_PARTIALLY_SCOPED" for v in cf["verdict_map"].values()) else "fail",
            "figures_and_triple_replay": "pass",
        },
        "decisive": {
            "numerical_contradiction": "clear" if (cuts_match and shapiro_match and a13_curve_match and disk_match) else "witness",
            "unresolved_anchor_divergence": "clear" if unres_resolved_cleanly else "witness",
            "verdict_flip_f123": "clear" if cf["verdict_map"]["F123"] == DESIGN["target_verdict"] else "witness",
            "lean_or_receipt_falsification": "clear" if lean_and_receipts_ok else "witness",
        },
        "counterfactual_replay": cf["verdict_map"],
        "material_amendments": amendments,
        "scope_correction": True,
    }

    verdict = classify(evidence)
    summary = {
        "audit_track": DESIGN["track"],
        "target_pr": DESIGN["target_pr"],
        "target_commit": DESIGN["target_commit"],
        "target_verdict": DESIGN["target_verdict"],
        "audit_verdict": verdict,
        "probe1": {
            "reproduce_at_72004ed0_passed": p1["clone_audit"]["reproduce_check_at_72004ed0"]["passed"],
            "pytest_at_72004ed0_passed": p1["clone_audit"]["pytest_at_72004ed0"]["passed"],
            "commit_72004ed0_strictly_scoped": p1["clone_audit"]["commit_diff_tree_72004ed0"]["strictly_scoped"],
            "outside_files_5687dc29_to_72004ed0": p1["clone_audit"]["diff_from_baseline_5687dc29_to_72004ed0"]["outside_file_count"],
            "isolated_baseline_passed": p1["tamper_audit"]["isolated_5687dc29_baseline_passed"],
            "fixture_count": p1["tamper_audit"]["fixture_count"],
        },
        "probe2": {
            "total_anchors": len(rows),
            "resolved_at_1344_5088": len(qual),
            "resolved_at_10176_20352_s64": len(qual) + p2_unres["comparisons"]["10176_s64_to_20352_s64"]["resolved_count_1e6"],
            "unresolved_8_drift_1344_to_5088": p2_unres["comparisons"]["1344_s16_to_5088_s32"]["max_resolution"],
            "unresolved_8_drift_5088_s32_to_10176_s32": p2_unres["comparisons"]["5088_s32_to_10176_s32"]["max_resolution"],
            "unresolved_8_drift_5088_s32_to_5088_s64": p2_unres["comparisons"]["5088_s32_to_5088_s64"]["max_resolution"],
            "unresolved_8_drift_10176_s64_to_20352_s64": p2_unres["comparisons"]["10176_s64_to_20352_s64"]["max_resolution"],
            "conventions": conv_counts,
            "reference_prefactor_S_norm": math.exp(0.5 * ref["conventions"]["symmetric_prefactor"]["log_norm_squared"]),
            "tree_im_max": max(r["tree_im_max"] for r in qual),
            "tree_im_negative_anchors": neg_im_delta0,
            "angular_blocks": len(ang_rows),
            "angular_deficits": ang_deficits,
            "angular_worst_deficit": ang_worst["toy_minus_cut_min_eigenvalue"],
            "angular_positive_im_aj_blocks": pos_im_aj,
            "angular_negative_im_aj_blocks": neg_im_aj,
        },
        "probe3": {
            "shapiro_mass_cells": tot_cells,
            "shapiro_full_neg": full_neg,
            "shapiro_sub_neg": sub_neg,
            "lowest_bump_crossing_mu2": low_cross["zero_mu_squared"],
            "lowest_bump_crossing_alpha": low_cross["alpha"],
            "lowest_bump_crossing_bracket": low_cross["fd_bracket"],
            "digamma_fixed_max_rel_err": p3_a13["digamma_shortcut_mpmath_audit"]["max_rel_err_digamma_hurwitz_fixed_horner"],
            "pr108_buggy_horner_rel_err_range": [
                p3_a13["digamma_shortcut_mpmath_audit"]["min_rel_err_pr108_buggy_horner"],
                p3_a13["digamma_shortcut_mpmath_audit"]["max_rel_err_pr108_buggy_horner"],
            ],
            "c2_mpmath_50dps_max_rel_diff": p3_a13["c2_mpmath_50dps_max_rel_diff_1_to_176"],
            "pinned_1000_5_exact_rel_err": p3_a13["optical_curve_endpoints"]["pinned_1000_5_rel_err"],
            "pinned_1000_5_pr108_bug_root_shift": a1000_row["root_rel_diff_buggy_vs_exact_at_2n"],
            "alpha21_cutoff_shifts": {
                "1n_to_2n": a21_row["shift_1n_to_2n_rel"],
                "2n_to_4n": a21_row["shift_2n_to_4n_rel"],
                "4n_to_8n": a21_row["shift_4n_to_8n_rel"],
                "8n_to_16n": a21_row["shift_8n_to_16n_rel"],
            },
        },
        "probe4": {
            "energies": [r["energy"] for r in p4_disk],
            "worst_mesh_drift_64_625": max(by_e[e]["worst_mesh_drift"] for e in (64, 100, 250, 625)),
            "worst_3contour_diff_64_625": max(by_e[e]["max_contour_difference"] for e in (64, 100, 250, 625)),
            "vs_pr108_rel_diffs": vs_pr108_max,
            "integrated_overshoots_64_625": overshoots_64_625,
            "s1600_contour_diff_015_vs_020": by_e[1600]["max_contour_difference"],
            "s1600_secants_625_1600": secants_625_1600,
            "s1600_all_below_2": all(v < 2.0 for v in secants_625_1600.values()),
        },
        "probe5": {
            "target_theorems": p5["target_lean_audit"]["theorem_count"],
            "target_mutations_killed": p5["target_lean_audit"]["mutations_killed_count"],
            "target_substance_counts": p5["target_lean_audit"]["substance_counts"],
            "audit_theorems": p5["audit_lean_certificate"]["theorem_count"],
            "audit_mutations_killed": p5["audit_lean_certificate"]["mutations_killed_count"],
            "audit_axioms": p5["audit_lean_certificate"]["axioms"],
            "gigalean_refs_resolved": p5["gigalean_readonly"]["all_cross_references_resolved"],
            "gigalean_vbm_writes": p5["gigalean_readonly"]["vbm_writes_performed"],
        },
        "counterfactuals": cf["verdict_map"],
        "sensitivity_counterfactuals": {k: v["verdict"] for k, v in cf["sensitivity_cases"].items()},
    }
    return summary, evidence, {"verdict": verdict, "evidence": evidence}


def main():
    summary, evidence, classification = build()
    (RESULTS / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (RESULTS / "evidence.json").write_text(json.dumps(evidence, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (RESULTS / "classification.json").write_text(json.dumps(classification, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"AUDIT VERDICT: {classification['verdict']}")
    print(json.dumps(summary["probe4"], indent=2))


if __name__ == "__main__":
    main()
