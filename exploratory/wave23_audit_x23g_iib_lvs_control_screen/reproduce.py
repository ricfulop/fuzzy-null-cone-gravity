"""Reproduce every number of Audit X23G.

  python3 -I -B reproduce.py                      exact/numerical core, Lean, verdict, handoff
  python3 -I -B reproduce.py --ks-dir D           also recount KS (D/alltoric.spec.gz and the stored
                                                  service responses D/cgi_*.html, sha256-pinned)
                                                  and rerun the tail fibration screen
  python3 -I -B reproduce.py --g23-dir G          also rerun 23G's archived suite in a scratch copy G
                                                  (git archive 54ba6d4 ... | tar -x -C <scratch>)
Without the optional directories the committed outputs/ks_recount.json, fibration_screen.json,
audit_23g_suite.json and audit_23g_lean.json are used as inputs (their sha256 are serialized in
the handoff).
"""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import audit_core  # noqa: E402
import verdict  # noqa: E402

AUDITED_COMMIT = "54ba6d46c072718499b59d290d5a49b850dca0e8"
BRANCH = "research/wave23-audit-x23g-iib-lvs-control-screen-2026-12-04"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"


def load(name):
    return json.loads((HERE / "outputs" / name).read_text())


def sha(name):
    return hashlib.sha256((HERE / "outputs" / name).read_bytes()).hexdigest()


def build_handoff(core, ks, fib, suite, lean, lean23):
    v = verdict.compute(core)
    a, k, fl = core["appendix_a"], core["ks_11_491"], core["flux_c1"]
    th = core["thresholds"]
    return {
        "audit": "X23G", "audited_track": "23G", "audited_commit": AUDITED_COMMIT,
        "branch": BRANCH, "base_commit": BASE, "core_link": 3, "criterion": "C1",
        "decision_owner": "user (Gate ii); orchestrator for PASS/HOLD/KILL",
        "family_verdict_23G": "REOPEN-POSSIBLE",
        "family_verdict": v["family_verdict"],
        "F3": v["F3"], "F7": v["F7"],
        "database_status": v["database_status"],
        "database_grades": v["database_grades"],
        "appendix_a_T1_T3": [v["row_grades"]["dP8 exchange App. A"]["T1"],
                             v["row_grades"]["dP8 exchange App. A"]["T3"]],
        "grades_23G_findings": v["grades_23G_findings"],
        "severity_tally": v["severity_tally"],
        "next_step": v["next_step"],
        "thresholds": {"pair_dP5": th["pair_dP5_threshold"],
                       "single_dP5": th["single_hole_threshold_by_kappa"]["4"],
                       "single_dP0": th["single_hole_threshold_by_kappa"]["9"],
                       "F2_crossing": th["F2_dP5_pair_crossing_abs_chi_hat"]},
        "appendix_a": {"chi_hat": a["chi_hat"], "u": a["u_leading"], "kappa": a["DZ"]["cube"],
                       "o7_cube": a["o7_cube"], "o7_euler": a["o7_euler"],
                       "h21_minus": a["h21_minus"], "cover_budget_before_flux":
                       a["d3_cover_total_before_flux"],
                       "u_sugra_gs0.1_a2pi": core["sugra"]["appA_gs0.1_a2pi"]["u_sugra"]},
        "ks_11_491": {"low_charge_coordinate": k["low_charge"]["coordinate"],
                      "abs_Q_cover": k["low_charge"]["abs_Q_cover"],
                      "chi_hat": k["low_charge"]["chi_hat"],
                      "h21_minus": k["low_charge"]["h21_minus"],
                      "any_diagonal_divisor": k["any_diagonal_divisor"],
                      "fibration_rho_base": [f["rho_base"] for f in k["fibrations"]],
                      "incompatible_cones": [f["incompatible_cones"] for f in k["fibrations"]],
                      "rays_into_2cone_interior": [f["rays_into_2cone_interior"]
                                                   for f in k["fibrations"]],
                      "c2_dot_coordinate_divisors": k["c2_dot_divisors"],
                      "unique_2face_triangulations": all(t == 1 for t in
                                                         k["fine_triangulations_per_2face"]),
                      "fibre_form_rank": k["fibre_form_rank_on_H11"],
                      "cover_budget": k["d3_cover_budget_SO8"]},
        "flux_c1": {"ks_refined_need_gt": fl["ks_11_491_low_charge"]["refined_need_gt"],
                    "ks_shortfall_factor": fl["ks_11_491_low_charge"]["shortfall_factor_refined"],
                    "appA_refined_need_gt": fl["appendix_A"]["refined_need_gt"],
                    "appA_shortfall_factor": fl["appendix_A"]["shortfall_factor_refined"]},
        "ks_recount": {"pairs": ks["selected_pairs"], "polytopes": ks["cgi_polytopes_total"],
                       "pairs_abs_chi_ge_551": ks["pairs_raw_abs_chi_ge_551"],
                       "pairs_abs_chi_ge_1101": ks["pairs_raw_abs_chi_ge_1101"],
                       "sha256": sha("ks_recount.json")},
        "tail_fibration_screen": {**fib["totals"], "sha256": sha("fibration_screen.json")},
        "suite_23G": {"baseline": suite["baseline_suite"]["summary"],
                      "handoff_fields": suite["handoff_leaf_fields"],
                      "handoff_caught": suite["handoff_mutations_caught"],
                      "verdict_probe": suite["verdict_probe"],
                      "sha256": sha("audit_23g_suite.json"),
                      "lean_theorems": lean23["theorems"],
                      "lean_axioms": lean23["auditor_probe"]["axioms"],
                      "lean_warnings": lean23["auditor_probe"]["warnings"],
                      "lean_mutation_returncodes": lean23["mutation_returncodes"],
                      "lean_rerun_identical": lean23["rerun_record_identical_to_committed"],
                      "lean_sha256": sha("audit_23g_lean.json")},
        "lean": {"theorems": lean["theorems"], "axioms": lean["axioms"],
                 "mutations_live": lean["mutations_live"], "warnings": lean["warnings"]},
        "remote_usd": 0, "pushed": False, "pull_request": False,
    }


def write_findings():
    lines = ["id\tseverity\tkind\tsubject\tevidence"]
    for fid, sev, kind, subj, ev in verdict.FINDINGS:
        lines.append("\t".join([fid, sev, kind, subj, ev]))
    (HERE / "findings.tsv").write_text("\n".join(lines) + "\n")


def main():
    args = sys.argv[1:]
    if "--ks-dir" in args:
        d = args[args.index("--ks-dir") + 1]
        subprocess.run([sys.executable, "-I", "-B", str(HERE / "ks_recount.py"), d], check=True)
        subprocess.run([sys.executable, "-I", "-B", str(HERE / "fibration_screen.py"), d], check=True)
    if "--g23-dir" in args:
        g = args[args.index("--g23-dir") + 1]
        subprocess.run([sys.executable, "-I", "-B", str(HERE / "audit_23g_suite.py"), g], check=True)
        subprocess.run([sys.executable, "-I", "-B", str(HERE / "audit_23g_lean.py"), g], check=True)
    core = audit_core.compute()
    (HERE / "outputs" / "audit_core.json").write_text(
        json.dumps(core, indent=1, sort_keys=True, allow_nan=False) + "\n")
    subprocess.run([sys.executable, "-I", "-B", str(HERE / "lean_gen.py")], check=True)
    subprocess.run([sys.executable, "-I", "-B", str(HERE / "lean_check.py")], check=True)
    handoff = build_handoff(core, load("ks_recount.json"), load("fibration_screen.json"),
                            load("audit_23g_suite.json"), load("lean_verification.json"),
                            load("audit_23g_lean.json"))
    (HERE / "wave24_handoff.json").write_text(
        json.dumps(handoff, indent=1, sort_keys=True, allow_nan=False) + "\n")
    write_findings()
    print(json.dumps({"family_verdict": handoff["family_verdict"], "F3": handoff["F3"],
                      "F7": handoff["F7"], "tally": handoff["severity_tally"]}, sort_keys=True))


if __name__ == "__main__":
    main()
