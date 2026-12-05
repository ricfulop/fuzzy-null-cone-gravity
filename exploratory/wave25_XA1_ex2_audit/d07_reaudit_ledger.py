"""X-A1-Ex2 audit: D07 re-audit ledger at @vertex 8d28dc9d (the b41d2f50 verdict file stays byte-unchanged).

Reads the committed D07 probe results (P5c v3, P5d, P5b) and the static checks listed below, and derives the
re-audit verdict with the frozen design_gate.json classes and severity rule: any open CRITICAL gives AUDIT_REFUTED,
any open MAJOR gives AUDIT_FINDINGS_MAJOR, any open MINOR or recorded note gives AUDIT_CONFIRMED_WITH_NOTES.
A finding is closed only if every one of its evidence predicates holds; a missing or malformed results file raises.
v2 (@calcite #9384, @pumice #9396): handoff_sha256 is hashed here from the 8d28dc9d blob, not copied from P5d, and
F03 also needs P5d's recorded handoff hash to equal it.
Producer blobs (@swift-cipher #9465, @pumice #9472): each of the five 8d28dc9d files is read with `git show` when the
commit is reachable, else from the vendored copy in d07_inputs/, and either way must match its sha256 in PRODUCER_PINS,
so the ledger regenerates the same bytes in a .git-less mirror.
Run from this folder: PYTHONDONTWRITEBYTECODE=1 uv run -q --isolated --no-project python -B d07_reaudit_ledger.py
"""
import hashlib
import json
import subprocess
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
TC, TP = "8d28dc9d", "exploratory/wave25_XA1_ex2_beta_g2_cert"
PRODUCER_PINS = {
    "certify_ex2_allspin.py": "0cfcd4a5f3302290c2086714b59907aac670bf77b333e7ab1c9c10c373b168a4",
    "report.md": "8f4eab4e27284b0f4cc338e06132a1fb9324f43ecd1093f086233ecae42931e0",
    "certify_g3_sm_and_ir.py": "e81408a08335499ca4c31a3af769113f1e424ca76ef1ecb87d18a723a07211f2",
    "results/e2_allspin_certification.json": "a702afd3fc0c4df0be9e0b98f2e173e067fc61f242abc62174554f2b9c749250",
    "wave25_handoff.json": "907d22a55990ea5b1e0869f9c60fdbd7a636e9bef1c73a2121c2bf53692e8a84",
}
PASS = "EX2_UNCONDITIONAL_CERTIFIED_G3_PASS"


def load(name):
    d = json.loads((HERE / name).read_text())
    if not isinstance(d, dict) or d.get("target_commit") != TC:
        raise ValueError(f"{name}: not a D07 results file")
    return d


def blob_bytes(rel, use_git=True):
    data = None
    if use_git:
        try:
            g = subprocess.run(["git", "show", f"{TC}:{TP}/{rel}"], cwd=HERE, capture_output=True)
            data = g.stdout if g.returncode == 0 else None
        except OSError:
            data = None
    if data is None:
        data = (HERE / "d07_inputs" / rel).read_bytes()
    if hashlib.sha256(data).hexdigest() != PRODUCER_PINS[rel]:
        raise ValueError(f"producer blob {rel} does not match its 8d28dc9d pin")
    return data


def blob(rel):
    return blob_bytes(rel).decode()


def main():
    p5c, p5d, p5b = load("p5c_results_8d28dc9d.json"), load("p5d_results_8d28dc9d.json"), load("p5b_results_8d28dc9d.json")
    cert = blob("certify_ex2_allspin.py")
    rep = blob("report.md")
    g3 = blob("certify_g3_sm_and_ir.py")
    e2 = json.loads(blob("results/e2_allspin_certification.json"))
    k = [e2["rays"][r]["T3"][c]["K4_and_growth"] for r in e2["rays"] for c in ("ig1", "ig2")]
    kmax = max(x["K_tot_ub"] for x in k)
    c0 = e2["rays"]["pi/2"]["T3"]["ig2"]["tail_ge_Bcut"]
    c0d = c0["c0_eff_quadratic_lb_dyadic"]
    c0_exact = Fraction(int(c0d["man"])) * Fraction(2) ** c0d["exp"]
    handoff_sha = hashlib.sha256(blob_bytes("wave25_handoff.json")).hexdigest()
    checks = {
        "F01_q_series_2k_minus_1": "Q(2 * k - 1) * a_k / Q(4)" in cert,
        "F01_q_series_64_over_4k_minus_63": "(Q(64) / Q(4 ** k) - Q(63))" in cert,
        "F02_residual_plus_sign": "abs(lin + qv * Qv)" in cert,
        "F02_exact_origin_values": "Q(7, 240) if s_idx == 1 else Q(3367, 240)" in cert,
        "F01_F02_K_tot_max_below_audit_bound_102p5": kmax < 102.5,
        "F03_p5c_f03_closed": p5c["f03_closed"] is True and p5c["classifier_ok"] is True
        and p5c["undetected"] == [] and p5c["f03_not_evidence_check"] == [],
        "F03_handoff_sha_matches_blob": p5d["handoff_sha256"] == handoff_sha,
        "F03_p5d_pass": p5d["P5d_pass"] is True and p5d["handoff_records_T3_remainder_constants"] is True
        and p5d["handoff_overall_verdict"] == PASS,
        "F04_report_rounds_down": "b_HMRV_max >= 3.6487e+25" in rep and ">= 7.1235e+25" in rep,
        "F05_p5c_tail_ir_closed": p5c["tail_ir_closed"] is True and p5c["tail_ir_undetected"] == [],
        "F05_p5b_all_detected": p5b["baseline_ok"] is True and p5b["undetected"] == [],
        "F06_directed_dyadic_down": c0d["direction"] == "down" and Fraction(c0["c0_eff_quadratic_lb"]) <= c0_exact
        and p5b["issue_3625_inward_decimal_still_shipped"] is False,
        "F07_print_rounding_ratio_recorded": "11.63" in rep and "841.36" in rep,
        "I01_comment_fixed": "463/700" in g3 and "0.672540" not in g3,
    }
    need = {"F01": ["F01_q_series_2k_minus_1", "F01_q_series_64_over_4k_minus_63", "F01_F02_K_tot_max_below_audit_bound_102p5"],
            "F02": ["F02_residual_plus_sign", "F02_exact_origin_values", "F01_F02_K_tot_max_below_audit_bound_102p5"],
            "F03": ["F03_p5c_f03_closed", "F03_p5d_pass", "F03_handoff_sha_matches_blob"],
            "F04": ["F04_report_rounds_down"], "F05": ["F05_p5c_tail_ir_closed", "F05_p5b_all_detected"],
            "F06": ["F06_directed_dyadic_down"], "F07": ["F07_print_rounding_ratio_recorded"], "I01": ["I01_comment_fixed"]}
    sev = {"F01": "MAJOR", "F02": "MAJOR", "F03": "MAJOR", "F04": "MINOR", "F05": "MINOR", "F06": "MINOR",
           "F07": "MINOR", "I01": "INFO"}
    findings = {f: {"severity": sev[f], "closed_at_d07": all(checks[c] for c in cs), "evidence": cs} for f, cs in need.items()}
    open_ = [f for f, v in findings.items() if not v["closed_at_d07"]]
    notes = ["I02 git-less test fallbacks (P5d pytest 17 passed, 0 skipped; ancestry checked from the repo)",
             "I03-I06 unchanged from b41d2f50",
             "S1 P5c scalar-only rows stop at scalar/dyadic consistency; coordinated scalar+dyadic numerical-guard "
             "coverage is peer evidence: #9252, #9229, #9310, #9321, #9296, #9322",
             "S2 F01/F02 at D07: code fixes checked statically here; local series and uniform residual by peers "
             "(#9274, #9288, #9292), Gronwall inputs (#9313), remainder arithmetic (#9268, #9273); the D07 Jet2D "
             "integrals (K_Phi, K_Psi) were not replayed independently, but the audit clean-room K_tot < 102.5 already "
             "bounds the remainder"]
    if any(sev[f] == "CRITICAL" for f in open_):
        verdict = "AUDIT_REFUTED"
    elif any(sev[f] == "MAJOR" for f in open_):
        verdict = "AUDIT_FINDINGS_MAJOR"
    elif open_ or notes:
        verdict = "AUDIT_CONFIRMED_WITH_NOTES"
    else:
        verdict = "AUDIT_CONFIRMED"
    out = {"schema": "wave25_XA1_ex2_audit_d07_ledger_v2", "target_commit": TC, "prior_verdict_commit": "b41d2f50",
           "prior_verdict": "AUDIT_FINDINGS_MAJOR", "handoff_sha256": handoff_sha,
           "K_tot_ub_max": kmax, "checks": checks, "findings": findings, "open_findings": open_, "notes": notes,
           "verdict_at_d07": verdict}
    (HERE / "d07_reaudit_ledger.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps({k2: out[k2] for k2 in ("verdict_at_d07", "open_findings", "K_tot_ub_max", "checks")}, indent=1))


if __name__ == "__main__":
    main()
