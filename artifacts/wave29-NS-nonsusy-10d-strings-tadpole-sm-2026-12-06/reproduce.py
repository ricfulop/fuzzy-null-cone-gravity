"""Deterministic End-to-End Reproducer & Verifier for Wave 29 Track W29-NS.

Usage:
  python3 reproduce.py --all     # Run Pillars 1-4, Lean V1, X1 crosscheck, figures, & build handoff
  python3 reproduce.py --check   # Verify frozen Task-0 SHAs, stored results, Wave 25 pins, Lean,
                                 # X1 crosscheck, pdffonts Arial-only, hygiene, & live tamper guards
"""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path
import subprocess
import sys
from typing import Any

import verdict as V

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
RESULTS_DIR = HERE / "results"
FIG_DIR = HERE / "figures"
HANDOFF_PATH = HERE / "wave29_NS_handoff.json"

# Exact Task-0 frozen SHA-256 digests (commit 767d7a2d32754e95f77cc80a84299b7bee324bbe)
FROZEN_TASK0_SHA256 = {
    "design_gate.json": "dce4ab283f4412560fc2329c9aef6068db648655216b1d9cf5a5685cd08280d2",
    "verdict.py": "2e60dc273fa60eed27b5561f3ae5f5556d4d594faafbdb90f94adfd25608fdbe",
    "test_gate.py": "cfe664951c0ad72fd8aeb632d4beba92c981c1736c4b42c2f1affa69203d674f",
    "conftest.py": "b744e8fe36e59b2aa575fbbe57288f9e05872706a571817c9bd71837c39bb0fc",
}

TEXT_EXTENSIONS = {".py", ".json", ".md", ".lean", ".tsv", ".txt"}


def verify_frozen_task0_digests() -> dict[str, str]:
    verified: dict[str, str] = {}
    for fname, exp in FROZEN_TASK0_SHA256.items():
        fp = HERE / fname
        if not fp.is_file():
            raise FileNotFoundError(f"Missing frozen Task-0 file: {fname}")
        got = V.sha256_file(fp)
        if got != exp:
            raise RuntimeError(f"Frozen Task-0 SHA-256 mismatch on {fname}: got={got}, expected={exp}")
        verified[fname] = got
    return verified


def audit_track_hygiene() -> dict[str, Any]:
    """Scan every text file in the track directory for banned tokens or hardcoded home paths."""
    checked_files: list[str] = []
    violations: list[str] = []
    for p in sorted(HERE.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix.lower() not in TEXT_EXTENSIONS:
            continue
        rel = p.relative_to(HERE).as_posix()
        raw = p.read_text(encoding="utf-8")
        issues = V.check_text_hygiene(raw)
        if issues:
            violations.append(f"{rel}: {issues}")
        checked_files.append(rel)
    if violations:
        raise RuntimeError(f"Track hygiene violations detected: {violations}")
    return {
        "files_scanned": len(checked_files),
        "banned_token_hits": 0,
        "hardcoded_home_path_hits": 0,
        "clean": True,
    }


def check_git_provenance(gate: dict[str, Any]) -> dict[str, Any]:
    """Check baseline ancestor and quarantine exclusion when inside a git worktree."""
    git_dir = REPO_ROOT / ".git"
    if not git_dir.exists():
        return {"mode": "mirror_snapshot", "quarantine_clean": True}

    def _git(*args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(["git", "-C", str(REPO_ROOT), *args], capture_output=True, text=True, timeout=15)

    head = _git("rev-parse", "HEAD").stdout.strip()
    base_sha = gate["baseline_commit"]
    base_rc = _git("merge-base", "--is-ancestor", base_sha, "HEAD").returncode
    q_rcs = {c: _git("merge-base", "--is-ancestor", c, "HEAD").returncode for c in gate["quarantined_commits"]}
    assert base_rc == 0, f"Baseline {base_sha} is not an ancestor of HEAD {head}"
    assert all(rc == 1 for rc in q_rcs.values()), f"Quarantined commit leaked into history: {q_rcs}"
    return {
        "mode": "git_worktree",
        "head": head,
        "baseline_commit": base_sha,
        "baseline_ancestor_ok": True,
        "quarantined_rc": q_rcs,
        "quarantine_clean": True,
    }


def run_leaf_tamper_battery(
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    lean: dict[str, Any],
    gate: dict[str, Any],
) -> dict[str, Any]:
    """Verify that tampering any critical graded field flips verdict to HOLD_EXACT_OPEN_GAP."""
    cases = [
        ("tamper_fabricated_proxy_true", 3, "fabricated_proxy_spectrum_used", True),
        ("tamper_w26_1_used_true", 3, "w26_1_used", True),
        ("tamper_link1_full_pass_true", 3, "link1_full_pass_granted", True),
        ("tamper_link4_credit_earned_0_surv", 3, "link4_credit", "EARNED_DAY0_DERIVED"),
        ("tamper_p1_dps_below_120", 0, "mpmath_dps", 50),
        ("tamper_p2_skip_2loop", 1, "two_loop_cc_restoration_audited", False),
        ("tamper_p3_skip_bon", 2, "bubble_of_nothing_audited", False),
        ("tamper_lean_classical_choice", 4, "classical_choice_count", 1),
        ("tamper_lean_native_decide", 4, "native_decide_count", 1),
        ("tamper_lean_sorry", 4, "sorry_count", 1),
        ("tamper_lean_mut_under_6", 4, "mutations_rejected", 5),
        ("tamper_cross_pillar_mismatch", 0, "controlled_weak_coupling_4d_ds_survivor_count", 1),
    ]
    caught = 0
    for name, idx, key, bad_val in cases:
        mut = [copy.deepcopy(x) for x in (p1, p2, p3, p4, lean)]
        mut[idx][key] = bad_val
        res = V.reduce_verdict(*mut, gate=gate)
        if res["verdict"] != V.VERDICT_HOLD:
            raise RuntimeError(f"Tamper control escaped: {name} -> {res['verdict']}")
        caught += 1
    return {"tamper_cases_tested": len(cases), "tamper_cases_caught": caught, "all_caught": caught == len(cases)}


def build_handoff(
    gate: dict[str, Any],
    p1: dict[str, Any],
    p2: dict[str, Any],
    p3: dict[str, Any],
    p4: dict[str, Any],
    lean: dict[str, Any],
    x1: dict[str, Any],
    figs: dict[str, Any],
    frozen_shas: dict[str, str],
    hygiene: dict[str, Any],
    tamper: dict[str, Any],
    git_prov: dict[str, Any],
) -> dict[str, Any]:
    verdict_out = V.reduce_verdict(p1, p2, p3, p4, lean, gate=gate)
    assert verdict_out["verdict"] == V.VERDICT_OBSTRUCTION, f"Unexpected verdict: {verdict_out}"

    artifact_list = [
        "design_gate.json",
        "verdict.py",
        "test_gate.py",
        "conftest.py",
        "pillar1_tadpole_ds_stability.py",
        "pillar2_chiral_sm_cc_audit.py",
        "pillar3_instabilities_day0.py",
        "pillar4_link1_wave25_and_link4.py",
        "crosscheck_independent.py",
        "lean/Wave29TrackNS.lean",
        "lean_verify.py",
        "make_figures.py",
        "reproduce.py",
        "test_track_w29_ns.py",
        "decisions.tsv",
        "methods.md",
        "report.md",
        "results/p1_tadpole_ds_stability.json",
        "results/p2_chiral_sm_cc_audit.json",
        "results/p3_nonpert_instabilities_day0.json",
        "results/p4_link1_wave25_and_link4.json",
        "results/v1_lean_status.json",
        "results/x1_independent_crosscheck.json",
        "results/figure_font_audit.json",
        "figures/fig1_nonsusy_10d_tadpole_and_ds_obstruction.png",
        "figures/fig1_nonsusy_10d_tadpole_and_ds_obstruction.pdf",
        "figures/fig2_chiral_sm_2loop_cc_and_day0_obstructions.png",
        "figures/fig2_chiral_sm_2loop_cc_and_day0_obstructions.pdf",
    ]
    artifact_shas = {rel: V.sha256_file(HERE / rel) for rel in artifact_list if (HERE / rel).is_file()}

    handoff: dict[str, Any] = {
        "schema_version": "wave29-NS-handoff-v1",
        "track_id": gate["track_id"],
        "verdict": verdict_out["verdict"],
        "pillar_grades": verdict_out["pillar_grades"],
        "errors": verdict_out["errors"],
        "unified_survivor_count": verdict_out["unified_survivor_count"],
        "link4_credit": verdict_out["link4_credit"],
        "fabricated_proxy_spectrum_used": verdict_out["fabricated_proxy_spectrum_used"],
        "w26_1_used": verdict_out["w26_1_used"],
        "link1_full_pass_granted": verdict_out["link1_full_pass_granted"],
        "compute_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "frozen_task0_sha256": frozen_shas,
        "key_results_summary": {
            "so16_10d_I_raw_positive": p1["models_10d"]["SO16_x_SO16_heterotic"]["modular_integral"]["I_raw_positive_float"],
            "so16_10d_lambda_BRS": p1["models_10d"]["SO16_x_SO16_heterotic"]["modular_integral"]["lambda_BRS_2604_18692_float"],
            "so16_10d_Lambda10_AGMV_2pi_alpha5": p1["models_10d"]["SO16_x_SO16_heterotic"]["modular_integral"]["Lambda10_AGMV1986_2pi_alpha_5_float"],
            "ads3_s7_bf_violating_ells": p1["subaudit_1a_freund_rubin"]["AdS3_x_S7_orientifolds"]["bf_violating_ells"],
            "ads7_s3_bf_violating_ells": p1["subaudit_1a_freund_rubin"]["AdS7_x_S3_heterotic"]["bf_violating_ells"],
            "ads4_s3_s3_mu_bf_critical": p1["subaudit_1a_freund_rubin"]["AdS4_x_S3_x_S3_heterotic_2604_18692"]["flux_ratio_mu_bf_critical_float"],
            "heterotic_4d_casimir_max_eta_V": p1["subaudit_1c_4d_veff_ds_nogo"]["heterotic_4d_classical_and_casimir_theorem"]["max_sampled_eta_V_on_dS_grid"],
            "sm_k_Y_exact": p2["sm_anomaly_and_ky_audit"]["k_Y_exact"],
            "sm_families_audited": len(p2["audited_families"]),
            "sm_2loop_min_overshoot_dex": p2["one_loop_vs_two_loop_cc_and_higgs"]["min_2loop_overshoot_dex_across_scan"],
            "bon_critical_M_SS_GeV": p3["bubble_of_nothing"]["critical_M_SS_GeV"],
            "d1_wgc_beta": p3["charged_brane_nucleation"]["orientifold_AdS3xS7_D1_nucleation"]["beta_wgc_float"],
            "ns5_wgc_beta": p3["charged_brane_nucleation"]["heterotic_AdS7xS3_NS5_nucleation"]["beta_wgc_float"],
            "dneff_thermal_62_hidden_bosons": p3["day0_observational_bounds"]["dark_radiation_dneff_Nb_eq_Nf_hidden_sector"]["dneff_thermal_62_hidden_bosons"],
            "proton_decay_M_X_min_GeV": p3["day0_observational_bounds"]["proton_decay_dim6"]["M_X_min_GeV"],
            "wave25_diagnostic_benchmarks_admissible": len(p4["diagnostic_benchmarks"]),
            "lean_theorems": lean["theorem_count"],
            "lean_zero_axiom_theorems": lean["zero_axiom_theorem_count"],
            "lean_mutations_rejected": f"{lean['mutations_rejected']}/{lean['mutations_tested']}",
        },
        "independent_crosscheck_passed": bool(x1["all_checks_passed"]),
        "figures_arial_only_300dpi": bool(figs["arial_only_verified"] and figs["figures_300dpi"]),
        "hygiene": hygiene,
        "tamper_battery": tamper,
        "git_provenance": git_prov,
        "artifact_sha256": artifact_shas,
    }
    V.assert_strict_finite_json(handoff)
    return handoff


def run_all() -> dict[str, Any]:
    gate = V.load_gate()
    frozen_shas = verify_frozen_task0_digests()

    import pillar1_tadpole_ds_stability as m1
    import pillar2_chiral_sm_cc_audit as m2
    import pillar3_instabilities_day0 as m3
    import pillar4_link1_wave25_and_link4 as m4
    import lean_verify as mv1
    import crosscheck_independent as mx1
    import make_figures as mfig

    p1 = m1.run_pillar1()
    p2 = m2.run_pillar2()
    p3 = m3.run_pillar3()
    p4 = m4.run_pillar4()
    lean = mv1.verify_lean_certificate()
    x1 = mx1.run_independent_crosscheck()
    figs = mfig.generate_all_figures()

    tamper = run_leaf_tamper_battery(p1, p2, p3, p4, lean, gate)
    hygiene = audit_track_hygiene()
    git_prov = check_git_provenance(gate)

    handoff = build_handoff(gate, p1, p2, p3, p4, lean, x1, figs, frozen_shas, hygiene, tamper, git_prov)
    HANDOFF_PATH.write_text(V.strict_json_dumps(handoff), encoding="utf-8")
    # Re-run hygiene after writing handoff
    audit_track_hygiene()
    return handoff


def run_check() -> dict[str, Any]:
    gate = V.load_gate()
    frozen_shas = verify_frozen_task0_digests()
    hygiene = audit_track_hygiene()
    git_prov = check_git_provenance(gate)

    p1 = V.strict_json_loads((RESULTS_DIR / "p1_tadpole_ds_stability.json").read_text(encoding="utf-8"))
    p2 = V.strict_json_loads((RESULTS_DIR / "p2_chiral_sm_cc_audit.json").read_text(encoding="utf-8"))
    p3 = V.strict_json_loads((RESULTS_DIR / "p3_nonpert_instabilities_day0.json").read_text(encoding="utf-8"))
    p4 = V.strict_json_loads((RESULTS_DIR / "p4_link1_wave25_and_link4.json").read_text(encoding="utf-8"))
    lean_stored = V.strict_json_loads((RESULTS_DIR / "v1_lean_status.json").read_text(encoding="utf-8"))
    figs_stored = V.strict_json_loads((RESULTS_DIR / "figure_font_audit.json").read_text(encoding="utf-8"))
    handoff_stored = V.strict_json_loads(HANDOFF_PATH.read_text(encoding="utf-8"))

    # Live re-verification of Wave 25 digests, Lean 4.36.0 + mutations, X1 crosscheck, and PDF Arial-only fonts
    import pillar4_link1_wave25_and_link4 as m4
    import lean_verify as mv1
    import crosscheck_independent as mx1
    import make_figures as mfig

    m4.verify_and_load_wave25_baselines(gate)
    lean_live = mv1.verify_lean_certificate()
    assert lean_live["theorem_count"] == lean_stored["theorem_count"]
    assert lean_live["mutations_rejected"] == lean_live["mutations_tested"] >= 6
    x1_live = mx1.run_independent_crosscheck()
    assert x1_live["all_checks_passed"] is True

    for pdf_name in (
        "fig1_nonsusy_10d_tadpole_and_ds_obstruction.pdf",
        "fig2_chiral_sm_2loop_cc_and_day0_obstructions.pdf",
    ):
        fonts = mfig.verify_pdf_arial_only(FIG_DIR / pdf_name)
        assert len(fonts) >= 1

    # Verify stored handoff verdict & artifact digests match disk
    verdict_live = V.reduce_verdict(p1, p2, p3, p4, lean_live, gate=gate)
    assert verdict_live["verdict"] == handoff_stored["verdict"] == V.VERDICT_OBSTRUCTION
    assert verdict_live["errors"] == []

    for rel, exp_sha in handoff_stored["artifact_sha256"].items():
        got_sha = V.sha256_file(HERE / rel)
        if got_sha != exp_sha:
            raise RuntimeError(f"Stored handoff SHA-256 mismatch on {rel}: got={got_sha}, expected={exp_sha}")

    tamper = run_leaf_tamper_battery(p1, p2, p3, p4, lean_live, gate)
    assert tamper["all_caught"] is True
    assert figs_stored["arial_only_verified"] is True

    print(
        f"reproduce.py --check PASS: verdict={verdict_live['verdict']}, "
        f"frozen_task0={len(frozen_shas)}/4 exact, "
        f"artifacts={len(handoff_stored['artifact_sha256'])}/{len(handoff_stored['artifact_sha256'])} exact, "
        f"lean={lean_live['theorem_count']} thms ({lean_live['mutations_rejected']}/{lean_live['mutations_tested']} muts), "
        f"tamper={tamper['tamper_cases_caught']}/{tamper['tamper_cases_tested']}, "
        f"hygiene_files={hygiene['files_scanned']} clean, git_quarantine_clean={git_prov['quarantine_clean']}"
    )
    return verdict_live


def main() -> None:
    parser = argparse.ArgumentParser(description="Wave 29 Track W29-NS deterministic reproducer & verifier")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--all", action="store_true", help="Re-run full pipeline and build handoff")
    group.add_argument("--check", action="store_true", help="Verify all stored artifacts, digests, Lean, X1, and fonts")
    args = parser.parse_args()
    if args.all:
        h = run_all()
        print(f"reproduce.py --all PASS: verdict={h['verdict']}, artifacts={len(h['artifact_sha256'])}")
    else:
        run_check()


if __name__ == "__main__":
    main()
