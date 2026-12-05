"""Deterministic offline checker & rebuilder for Wave 25 X-B6b Audit."""

from __future__ import annotations

import argparse
import hashlib
import pathlib
import subprocess
import sys
from typing import Any

HERE = pathlib.Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_b6b  # noqa: E402
import make_figure  # noqa: E402
from verdict import (  # noqa: E402
    REQUIRED_PROBES,
    compute_verdict,
    dumps_json_strict,
    load_json_strict,
)

TASK0_FREEZE_COMMIT = "5afdfe22a41038df839b00df7e4959b2a2fdbec2"
PDFFONTS_BIN = "/opt/homebrew/bin/pdffonts"


def _sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_handoff_every_leaf(
    handoff: dict[str, Any],
    results: dict[str, Any],
    lean_status: dict[str, Any],
    gate: dict[str, Any],
    base_dir: pathlib.Path = HERE,
) -> list[str]:
    """Validate EVERY SINGLE LEAF of handoff.json against live derived results, gate, and artifacts."""
    mismatches: list[str] = []

    def chk(path: str, actual: Any, expected: Any) -> None:
        if type(actual) is not type(expected) or actual != expected:
            mismatches.append(f"{path}: got {actual!r}, expected {expected!r}")

    p1 = results["probes"]["P1"]
    p2 = results["probes"]["P2"]
    p3 = results["probes"]["P3"]
    p5 = results["probes"]["P5"]
    p6 = results["probes"]["P6"]
    recomputed_verdict = compute_verdict(results["findings"], REQUIRED_PROBES)
    w2_hit = next(x for x in p3["same_sign_missed_weak_coupling_passes"] if x["witness_index"] == 2)
    d2_hit = next(x for x in p3["same_sign_missed_weak_coupling_passes"] if x["witness_index"] == -1)

    chk("schema", handoff.get("schema"), "wave25_xb6b_audit_handoff_v1")
    chk("audit_lane", handoff.get("audit_lane"), "wave25_XB6b_torsion_free_gv_audit")
    chk("auditor", handoff.get("auditor"), gate["auditor"]["handle"])
    chk("auditor_model_family", handoff.get("auditor_model_family"), gate["auditor"]["model_family"])
    chk("target_builder", handoff.get("target_builder"), gate["target"]["builder_handle"])
    chk("target_commit", handoff.get("target_commit"), gate["target"]["pinned_commits"]["target_head_commit"])
    chk("task0_freeze_commit", handoff.get("task0_freeze_commit"), TASK0_FREEZE_COMMIT)
    chk("design_gate_sha256", handoff.get("design_gate_sha256"), _sha256(base_dir / "design_gate.json"))
    chk("verdict_py_sha256", handoff.get("verdict_py_sha256"), _sha256(base_dir / "verdict.py"))
    chk("verdict", handoff.get("verdict"), recomputed_verdict["verdict"])
    chk("completed_probes", handoff.get("completed_probes"), recomputed_verdict["completed_probes"])

    counts = handoff.get("counts", {})
    for g, expected_cnt in recomputed_verdict["counts"].items():
        chk(f"counts.{g}", counts.get(g), expected_cnt)

    cm = handoff.get("core_verified_metrics", {})
    chk("core_verified_metrics.pinned_files_verified", cm.get("pinned_files_verified"), p1["pinned_files_count"])
    chk("core_verified_metrics.unmodified_target_pytest_passed", cm.get("unmodified_target_pytest_passed"), p1["unmodified_pytest_passed"])
    chk("core_verified_metrics.total_lattice_classes_verified", cm.get("total_lattice_classes_verified"), p2["totals"]["total_lattice_classes"])
    chk("core_verified_metrics.total_nonzero_gv_verified", cm.get("total_nonzero_gv_verified"), p2["totals"]["total_nonzero_gv"])
    chk("core_verified_metrics.bad_integrability_count", cm.get("bad_integrability_count"), p2["totals"]["total_bad_integrability"])
    chk("core_verified_metrics.non_integer_gv_count", cm.get("non_integer_gv_count"), p2["totals"]["total_non_integer_gv"])
    chk("core_verified_metrics.d06_smax13_classes", cm.get("d06_smax13_classes"), p2["d06_smax13_replay"]["total_classes"])
    chk("core_verified_metrics.d06_smax13_w12_5th_shell", cm.get("d06_smax13_w12_5th_shell"), p2["d06_smax13_replay"]["w12_fifth_shell_13_over_8_sum"])
    chk("core_verified_metrics.opp_sign_13_max_gs_rel_diff", cm.get("opp_sign_13_max_gs_rel_diff"), p3["opp_sign_max_gs_rel_diff_vs_b6b"])
    chk("core_verified_metrics.opp_sign_13_max_w0_rel_diff", cm.get("opp_sign_13_max_w0_rel_diff"), p3["opp_sign_max_w0_rel_diff_vs_b6b"])

    m1 = handoff.get("major_amendments", {}).get("XB6B_M1_same_sign_racetracks", {})
    chk("major_amendments.XB6B_M1.ks74_28_w2_Q_PFV", m1.get("ks74_28_w2_Q_PFV"), w2_hit["Q_PFV"])
    chk("major_amendments.XB6B_M1.ks74_28_w2_tau_re", m1.get("ks74_28_w2_tau_re"), w2_hit["five_shell_80dps"]["tau_re"])
    chk("major_amendments.XB6B_M1.ks74_28_w2_gs_5shell", m1.get("ks74_28_w2_gs_5shell"), w2_hit["five_shell_80dps"]["gs"])
    chk("major_amendments.XB6B_M1.ks74_28_w2_gs_DW0", m1.get("ks74_28_w2_gs_DW0"), w2_hit["five_shell_80dps"]["covariant_DW"]["gs"])
    chk("major_amendments.XB6B_M1.ks74_28_w2_w0_dkm", m1.get("ks74_28_w2_w0_dkm"), w2_hit["five_shell_80dps"]["w0_dkm"])
    chk("major_amendments.XB6B_M1.ks74_28_w2_case1_margin", m1.get("ks74_28_w2_case1_margin"), w2_hit["case1_73_over_2_margin"])
    chk("major_amendments.XB6B_M1.ks74_28_2x2_Q_PFV", m1.get("ks74_28_2x2_Q_PFV"), d2_hit["Q_PFV"])
    chk("major_amendments.XB6B_M1.ks74_28_2x2_tau_re", m1.get("ks74_28_2x2_tau_re"), d2_hit["five_shell_80dps"]["tau_re"])
    chk("major_amendments.XB6B_M1.ks74_28_2x2_gs_5shell", m1.get("ks74_28_2x2_gs_5shell"), d2_hit["five_shell_80dps"]["gs"])
    chk("major_amendments.XB6B_M1.ks74_28_2x2_gs_DW0", m1.get("ks74_28_2x2_gs_DW0"), d2_hit["five_shell_80dps"]["covariant_DW"]["gs"])
    chk("major_amendments.XB6B_M1.ks74_28_2x2_w0_dkm", m1.get("ks74_28_2x2_w0_dkm"), d2_hit["five_shell_80dps"]["w0_dkm"])
    chk("major_amendments.XB6B_M1.amended_ks74_28_pass_count", m1.get("amended_ks74_28_pass_count"), 1)
    chk("major_amendments.XB6B_M1.amended_total_weak_gs_small_w0_count", m1.get("amended_total_weak_gs_small_w0_count"), 18)
    chk("major_amendments.XB6B_M1.amended_lp_s2_pass_count", m1.get("amended_lp_s2_pass_count"), 14)
    chk("major_amendments.XB6B_M1.amended_lp_5shell_complete_count", m1.get("amended_lp_5shell_complete_count"), 12)

    m2 = handoff.get("major_amendments", {}).get("XB6B_M2_handoff_tamper_gap", {})
    chk("major_amendments.XB6B_M2.target_handoff_total_leaves", m2.get("target_handoff_total_leaves"), p5["handoff_total_leaves"])
    chk("major_amendments.XB6B_M2.target_handoff_unchecked_leaves", m2.get("target_handoff_unchecked_leaves"), p5["handoff_unchecked_by_reproduce_count"])
    chk("major_amendments.XB6B_M2.live_tamper_reproduce_rc", m2.get("live_tamper_reproduce_rc"), p5["live_tamper_11_leaves_plus_4_inputs_reproduce_rc"])
    chk("major_amendments.XB6B_M2.live_tamper_tautological_test_rc", m2.get("live_tamper_tautological_test_rc"), p5["live_tamper_11_leaves_tautological_pytest_rc"])

    ln = handoff.get("lean", {})
    chk("lean.lean_version", ln.get("lean_version"), lean_status["lean_version"])
    chk("lean.source_sha256", ln.get("source_sha256"), lean_status["source_sha256"])
    chk("lean.theorem_count", ln.get("theorem_count"), lean_status["theorem_count"])
    chk("lean.axiom_free_theorem_count", ln.get("axiom_free_theorem_count"), lean_status["axiom_free_theorem_count"])
    chk("lean.mutations_failed", ln.get("mutations_failed"), lean_status["mutations_failed"])
    chk("lean.mutations_total", ln.get("mutations_total"), lean_status["mutations_total"])
    chk("lean.zero_classical_choice", ln.get("zero_classical_choice"), lean_status["checks"]["zero_classical_choice"])
    chk("lean.matches_p6", ln.get("theorem_count"), p6["theorem_count"])

    pins = handoff.get("pinned_artifacts_sha256", {})
    for key, rel in (
        ("audit_results_json", "audit_results.json"),
        ("lean_status_json", "lean_status.json"),
        ("figure_png", "xb6b_audit_overview.png"),
        ("figure_pdf", "xb6b_audit_overview.pdf"),
    ):
        chk(f"pinned_artifacts_sha256.{key}", pins.get(key), _sha256(base_dir / rel))

    return mismatches


def verify_committed() -> dict[str, Any]:
    gate = load_json_strict(HERE / "design_gate.json")
    prior_res = load_json_strict(HERE / "audit_results.json")
    prior_lean = load_json_strict(HERE / "lean_status.json")
    prior_ho = load_json_strict(HERE / "handoff.json")

    mismatches: list[str] = []

    # 1. Task 0 freeze immutability vs commit 5afdfe22 (when inside git repo)
    if audit_b6b._has_git_repo():
        for fn in ("design_gate.json", "verdict.py"):
            frozen = audit_b6b._git_cmd(
                "show", f"{TASK0_FREEZE_COMMIT}:exploratory/wave25_XB6b_torsion_free_gv_audit/{fn}"
            )
            if frozen.returncode != 0 or frozen.stdout != (HERE / fn).read_bytes():
                mismatches.append(f"Task0 freeze drift on {fn}")

    # 2. Validate every leaf of handoff.json against committed files
    mismatches.extend(validate_handoff_every_leaf(prior_ho, prior_res, prior_lean, gate, HERE))

    # 3. Re-execute all 6 probes in memory (without overwriting committed files) and verify exact match
    import tempfile

    with tempfile.TemporaryDirectory(prefix="xb6b_repro_") as td:
        target_dir, has_git = audit_b6b._extract_target_tree(gate, pathlib.Path(td))
        fp1 = audit_b6b.run_probe_p1(gate, target_dir, has_git)
        fp2, cache_p2 = audit_b6b.run_probe_p2(target_dir)
        fp3 = audit_b6b.run_probe_p3(target_dir, cache_p2)
        fp4 = audit_b6b.run_probe_p4(target_dir)
        fp5 = audit_b6b.run_probe_p5(target_dir)
    fp6 = audit_b6b.verify_audit_lean(None)

    # Compare non-git-dependent parts of P1, and exact equality for P2-P6
    if has_git:
        if fp1 != prior_res["probes"]["P1"]:
            mismatches.append("P1 mismatch vs committed audit_results.json")
    else:
        for k in (
            "pinned_files_count",
            "pin_mismatches",
            "strict_json_files_checked",
            "strict_json_errors",
            "banned_token_hits",
            "disallowed_control_hits",
            "unmodified_pytest_returncode",
            "unmodified_pytest_passed",
            "pass",
        ):
            if fp1[k] != prior_res["probes"]["P1"][k]:
                mismatches.append(f"P1.{k} mismatch in standalone mode")

    for name, fresh, prior in (
        ("P2", fp2, prior_res["probes"]["P2"]),
        ("P3", fp3, prior_res["probes"]["P3"]),
        ("P4", fp4, prior_res["probes"]["P4"]),
        ("P5", fp5, prior_res["probes"]["P5"]),
        ("P6", fp6, prior_res["probes"]["P6"]),
    ):
        if fresh != prior:
            mismatches.append(f"{name} mismatch vs committed audit_results.json")

    if fp6 != prior_lean:
        mismatches.append("lean_status.json mismatch vs fresh P6")

    fresh_findings = audit_b6b.build_findings(fp1, fp2, fp3, fp4, fp5, fp6)
    fresh_verdict = compute_verdict(fresh_findings, REQUIRED_PROBES)
    if fresh_findings != prior_res["findings"]:
        mismatches.append("findings mismatch vs committed audit_results.json")
    if fresh_verdict != prior_res["verdict_summary"]:
        mismatches.append("verdict_summary mismatch vs committed audit_results.json")

    # 4. Verify PDF embeds Arial fonts only
    pf = subprocess.run([PDFFONTS_BIN, str(HERE / "xb6b_audit_overview.pdf")], capture_output=True, text=True, check=True)
    flines = [ln.split()[0] for ln in pf.stdout.splitlines()[2:] if ln.strip()]
    if not flines or not all("Arial" in f for f in flines):
        mismatches.append(f"Non-Arial fonts in xb6b_audit_overview.pdf: {flines}")

    return {
        "check": "PASS" if not mismatches else "FAIL",
        "mismatches": mismatches,
        "mismatch_count": len(mismatches),
        "verdict": prior_ho["verdict"],
        "counts": prior_ho["counts"],
        "lean_theorems": prior_lean["theorem_count"],
        "lean_mutations": f"{prior_lean['mutations_failed']}/{prior_lean['mutations_total']}",
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    if args.check:
        out = verify_committed()
        print(dumps_json_strict(out).strip())
        return 0 if out["mismatch_count"] == 0 else 1
    audit_b6b.run_all_audit()
    make_figure.make_audit_figure()
    out = verify_committed()
    print(dumps_json_strict(out).strip())
    return 0 if out["mismatch_count"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
