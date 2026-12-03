"""Build x17d_handoff.json from the audit ledgers in results/ plus the audit's recorded judgments.

`build()` is the single source of the handoff; test_x17d_audit.py asserts that the committed JSON equals
`build()` and that altering any leaf breaks that equality.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")

AUDITED_COMMIT = "7b7c4ac1a5a345471edb6777768ae80fc818e019"
AUDITED_BRANCH = "research/wave17-track17d-ikkt-polarized-localization-2026-12-03"
BASE_COMMIT = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BRANCH = "research/wave17-audit-x17d-ikkt-polarized-localization-2026-12-03"

FINDINGS = [
    # id, severity, 17D claim or new item, one-line statement
    ("C1", "VERIFIED_PASS", "17D task 1: localized measure, normalization and N=2 anchors",
     "Independent re-derivation: C_R chain to 2.8e-14, prefactor chain to 5.7e-14, first-principles eigenvalue "
     "product to 3e-14, five 16D anchors reproduced (T1 <= 3.7e-13, T2 root to 2.5e-13, T3 = 5/4 exact)."),
    ("C2", "VERIFIED_PASS", "17D task 2: SU(3) every sector, two quadratures",
     "Audit trapezoid (unsorted R^(k-1), different coordinates/nodes/error control) agrees with 17D's tensor rule "
     "to <= 1.0e-12 per sector Z and with its adaptive rule to <= 2.5e-7, inside 17D's own error estimates."),
    ("C2b", "VERIFIED_PASS", "17D task 2: SU(3) exact residues 10/9 and published sectors",
     "Independent exact engine: 1000/1029 + 499/51450 + 20003/154350 = 10/9; every coordinate choice identical."),
    ("C3", "VERIFIED_PASS", "17D task 3: SU(4) every sector, two quadratures",
     "Same agreement as C2 for all 15 SU(4) sector-mass rows; totals agree to 2.0e-13 (tensor) and 3.2e-8 (adaptive)."),
    ("C3b", "VERIFIED_PASS", "17D task 3: SU(4) residue sum 21/16",
     "Identical five sector rationals; all 768 tree/order/orientation choices for (1,1,1,1) give one value; "
     "pole-splitting deformation limit agrees to 6.7e-14."),
    ("C4", "VERIFIED_PASS", "17D task 4: CPU budget 6.63 CPU-s",
     "Consistent with this audit's replays of 17D's code (about 6.8 CPU-s per full real-sector pass under load)."),
    ("C5", "VERIFIED_PASS", "17D Lean: 10 theorems, empty axiom list, 3 live mutations",
     "Replayed from a clean clone: lean_results.json reproduced byte-identical; scope statement is accurate."),
    ("C6", "VERIFIED_PASS", "17D Gate-4 bridge note (labelled OPEN by 17D)",
     "Scoped correctly: no equation of polarized localization with full-phase IKKT, no regulator equation, "
     "no promotion to gravitational consistency; 17D's OPEN label stands."),
    ("C7", "MINOR", "17D MINOR: printed minimum 4.2046(5)",
     "Confirmed: root 4.204650425067, central printed value off by 1.2e-5 relative, within its quoted digit."),
    ("C8", "MINOR", "17D MINOR: Eq. (4.53) transcription",
     "Confirmed: 49/3 should be 49/4, the pole 9i/4 should be 9i/2, and C_(1,2) is redundant (the explicit "
     "constant already reproduces Eq. (4.54) exactly)."),
    ("F1", "MINOR", "new: report.md byte corruption",
     "report.md holds 8 FF, 4 CR, 1 BS and 0 of 69 inline-math spans keep a backslash; all other 17D files are "
     "clean; 17D's hygiene test has no control-byte check and should have had one."),
    ("F2", "MINOR", "new: common-mode blind spot of 17D's real-Omega validation",
     "5 of 8 injected N>=3 normalization mutations (M4-M8, total-Z errors 0.4% to 3600%) pass every 17D check; "
     "disclosed sharing, numbers verified correct by the independent table."),
    ("O1", "OPEN", "residue prescription beyond the tested N",
     "Exact sums match sum_{d|N} 1/d^2 for N = 2..5; at N = 6, 10 of 11 sectors are exact and the trivial sector "
     "(1,1,1,1,1,1) stopped at the 1200 CPU-s cap, so its required value is a prediction; a proof of the "
     "prescription and of coordinate independence for general N is open."),
    ("O2", "OPEN", "rigorous error enclosure of the real-Omega values",
     "Agreement of two independent implementations is numerical evidence, not an interval enclosure."),
]

RECOMMENDATION = (
    "Unprotected observable: <Tr X3^2> and <Tr X10^2> separately for SU(3) polarized IKKT at Omega = 4.2 and 8 by "
    "CPU RHMC with Pfaffian-phase reweighting, using this audit's localized <Tr phi^2> = <Tr X3^2> - <Tr X10^2> "
    "(sector-resolved, two independent implementations) as a hard in-run acceptance gate.")


def load(name):
    with open(os.path.join(RES, name)) as fh:
        return json.load(fh)


def tally():
    out = {k: 0 for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    for _, sev, _, _ in FINDINGS:
        out[sev] += 1
    return out


def build():
    trap = load("trapezoid.json")
    comp = load("comparison.json")
    res = load("residues.json")
    high = load("residues_high.json")
    mut = load("mutations.json")["results"]
    anc = load("anchors_n2.json")
    hyg = load("hygiene_17d.json")
    rerun = load("track17d_rerun.json")
    jm = load("json_mutations_17d.json")
    i17 = load("identity_17d.json")
    lean = load("lean_results.json")
    ref8 = load("refine_omega8.json")
    sens = res["sensitivity"]
    residues = {f"N{n}": {"total": res["default"][n]["total"], "match": res["default"][n]["match"]} for n in ("2", "3", "4")}
    residues["N5"] = {"total": high["N5"]["total"], "match": high["N5"]["match"]}
    residues["N6"] = ({"total": high["N6"]["total"], "match": high["N6"]["match"]} if high["N6"].get("complete")
                      else {"total": None, "match": None, "unfinished_sectors": high["N6"]["unfinished_sectors"]})
    report_ctrl = hyg["files"]["report.md"]
    return {
        "audit": "X17D",
        "auditor_model": "claude-opus-5.5",
        "branch": BRANCH,
        "base_commit": BASE_COMMIT,
        "audited_track": "17D",
        "audited_commit": AUDITED_COMMIT,
        "audited_branch": AUDITED_BRANCH,
        "verdict_on_17d_pass": "CONFIRMED",
        "severity_tally": tally(),
        "findings": [{"id": i, "severity": s, "item": c, "statement": t} for i, s, c, t in FINDINGS],
        "units": "Z_SU / P_N, P_N = (2 pi)^((10N+11)(N-1)/2) / (sqrt(N) prod_{k<N} k!)",
        "totals": [{"N": t["N"], "omega": t["omega"], "Z_SU_over_PN": t["Z_SU_over_PN_audit"],
                    "trphi2_SU": t["trphi2_SU_audit"], "rel_dev_Z_17d_gauss": t["rel_dev_Z_gauss"],
                    "rel_dev_Z_17d_adaptive": t["rel_dev_Z_adaptive"],
                    "rel_dev_trphi2_17d_gauss": t["rel_dev_trphi2_gauss"],
                    "rel_dev_trphi2_17d_adaptive": t["rel_dev_trphi2_adaptive"]} for t in comp["totals"]],
        "sector_agreement": comp["summary"],
        "omega8_refinement_max_rel_17d_gauss_vs_reference": max(r["rel_z_17d_gauss_vs_ref"] for r in ref8["rows"]),
        "omega8_primary_grid_max_rel_error": max(r["rel_z_primary_step1_vs_ref"] for r in ref8["rows"]),
        "identity_dlogZ_eq_3Om_over_32_trphi2": {
            "audit_max_rel_diff": max(d["rel_diff"] for d in trap["derivative"]),
            "track17d_gauss_max_rel_diff": max(r["rel_diff"] for r in i17["rows"] if r["rule"] == "gauss"),
            "track17d_adaptive_max_rel_diff": max(r["rel_diff"] for r in i17["rows"] if r["rule"] == "adaptive")},
        "residues": residues,
        "residue_coordinate_choices": {k: {"n_choices": v["n_choices"], "n_distinct": len(v["distinct_values"])}
                                       for k, v in sens.items()},
        "residue_deformation_max_rel_dev": max(r["rel_dev"] for v in res["deformation"].values() for r in v["rows"]
                                               if r["eps"].startswith("richardson")),
        "n2_anchors": {"T1_max_rel_err": max(r["rel_err"] for r in anc["T1"]),
                       "T2_zero_of_trphi2": anc["T2"]["zero_of_trphi2_audit"],
                       "T3_total": anc["T3"]["total"],
                       "T4_rel_dev_omega8": anc["T4"][0]["rel_dev"], "T5_rel_dev_omega0p05": anc["T5"][0]["rel_dev"]},
        "common_mode_mutations": {n: {"caught_by_17d": r["caught_by_17D_independent_checks"],
                                      "caught_by_audit_table": bool(r.get("D4_flags_at_1e-6"))}
                                  for n, r in mut.items() if n != "M0_baseline"},
        "track17d_json_mutations_caught": f"{sum(r['caught'] for r in jm['mutations'])}/{len(jm['mutations'])}",
        "track17d_report_md_control_bytes": report_ctrl["control_counts"],
        "track17d_report_md_math_spans_with_backslash": f"{report_ctrl['spans_with_backslash']}/{report_ctrl['math_spans']}",
        "track17d_files_with_control_bytes": hyg["files_with_control_bytes"],
        "track17d_rerun": {"pytest": rerun["pytest_summary"], "lean_theorems": rerun["lean_theorems"],
                           "lean_axioms": rerun["lean_axioms"], "lean_mutations_rejected": rerun["lean_mutations_rejected"],
                           "lean_results_byte_identical": rerun["lean_results_reproduced_byte_identical"],
                           "mirror_identical_to_commit": rerun["mirror_identical_to_commit"],
                           "ancestry_exit_codes": rerun["ancestry_exit_codes"]},
        "audit_lean": {"theorems": len(lean["theorems"]), "axioms": lean["axioms"], "warnings": lean["warnings"],
                       "sorry": lean["sorry"],
                       "mutations_rejected": sum(m["rejected_inside_theorem"] for m in lean["mutations"])},
        "wave18_recommendation": RECOMMENDATION,
        "gpu_eligible": False,
        "gpu_job_spec": None,
        "remote_spend_usd": 0,
        "pushed": False,
        "pull_request": False,
    }


def check_exact():
    """Exact identities quoted in the report (used by the tests)."""
    c12 = Fraction(2 ** 35 * 125, 3) * Fraction(499, 51450) * Fraction(128, 125) * Fraction(3, 4)
    return {"eq_4_53_without_C12_reproduces_4_54": c12 == Fraction(2 ** 40 * 499, 51450)}


if __name__ == "__main__":
    with open(os.path.join(HERE, "x17d_handoff.json"), "w") as fh:
        json.dump(build(), fh, indent=1, allow_nan=False)
        fh.write("\n")
    print(json.dumps(build()["severity_tally"]), check_exact())
