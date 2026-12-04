"""Track 21E handoff JSON for the orchestrator and other tracks (CONDITIONAL; no derived Gate 5 credit).

Every headline field is copied from power_results.json, lean_check.json and budget_ledger.json; test_21e.py
re-derives them and checks the sha256 of every listed file, so an edited field fails the tests.
"""
import emu21e as E  # thread caps first

FREEZE = "366e2db1e02376aaad0ffcec3e2d5c3bc359c03d"
HASHED = ("prereg_21e.json", "Prereg21E.lean", "Bridge21E.lean", "emu21e.py", "power21e.py", "crosscheck21e.py",
          "summarize21e.py", "make_figures.py", "lean_check.py", "reproduce.py", "test_21e.py", "decisions.tsv",
          "report.md", "power_results.json", "cells_results.json", "joint_results.json", "sens_results.json",
          "crosscheck_results.json", "dr2_check.json", "lean_check.json", "budget_ledger.json")

RECOMMENDATION = "HOLD"
RECOMMENDATION_SCOPE = ("Keep the 21E freeze in the Gate 5 record, DORMANT, labeled CONDITIONAL and UNDERPOWERED "
                        "(mode-C kill power <= 0.046 at every DR2 CPL best fit); evaluate it once when DR3 BAO is "
                        "public; give a non-rejection no evidential weight and do not count 21E as an effective Gate 5 "
                        "falsifier. No derived Gate 5 credit. Any DR3 verdict carries the DR2-inheritance disclosure "
                        "(conditional false kill under Lambda 1.3e-3; Lambda-variant 3.9%). The orchestrator decides.")


def main():
    r = E.load("power_results.json")
    lc = E.load("lean_check.json")
    led = E.load("budget_ledger.json")
    x = E.load("crosscheck_results.json")
    h = r["headline"]
    out = {
        "track": "Wave 21 Track 21E: the conditional dark-stress bridge",
        "label": r["label"],
        "falsifier_status": "DORMANT",
        "dr3_bao_public": False,
        "dr3_metadata_checks_utc": ["2026-12-04T02:00:00Z", "2026-12-04T05:23Z"],
        "recommendation": RECOMMENDATION,
        "recommendation_scope": RECOMMENDATION_SCOPE,
        "prereg": {"file": "prereg_21e.json", "sha256": r["prereg"]["sha256"], "freeze_commit": FREEZE,
                   "freeze_time_utc": E.load("prereg_21e.json")["freeze_time_utc"],
                   "precedes_results_commit": True},
        "frozen_rule": {"statistic": "17F Q (A_L free) and Q_Lambda, closed testing",
                        "threshold_program_familywise_p": 0.0027, "K_program": 8,
                        "per_cell_alpha": 0.0027 / 120, "familywise": "union bound x5 (C2-C6), Bonferroni x3 (SN), x K",
                        "outcome_labels": ["KILL_BRIDGE", "KILL_LAMBDA_ONLY", "NOT_REJECTED", "HOLD", "DORMANT"]},
        "dr3_precision": {"model": "C3 = (V2/V3) C2", "V3_over_V2_central": 5 / 3, "sensitivity": [1.4, 2.0],
                          "sources": ["arXiv:2503.14738", "arXiv:1611.00036", "desi.lbl.gov/for-scientists",
                                      "19F 32bc5ed / X19F 4f1a30f"]},
        "headline": h,
        "mode_C_K8_family_power_at_CPL_truths": {t: h["mode_C_K8"][t]["family_Q"]
                                                for t in ("T_Union3", "T_DES", "T_PantheonPlus")},
        "lean": {"theorems": {f["file"]: f["n_theorems"] for f in lc["files"]},
                 "warnings": sum(f["warnings"] for f in lc["files"]), "sorry": any(f["sorry"] for f in lc["files"]),
                 "axioms_ok": all(f["axioms_ok"] for f in lc["files"]), "n_live_mutations": lc["n_live_mutations"],
                 "certified": ["Bridge21E.bridgeNonPhantom", "Bridge21E.bridgeNonPhantomEverywhere",
                               "Bridge21E.measuredEqualsDark", "Bridge21E.measuredNonPhantom",
                               "Bridge21E.cplNonPhantomIff", "Bridge21E.lambdaImpliesBridge"],
                 "premise_not_certified": "hTmpl: the separately conserved template equals the true standard density "
                                          "(B2 plus a matched anchor, by ODE uniqueness)"},
        "crosscheck": {"map_max_abs_difference": x["map_check"]["max_abs_residual_difference"],
                       "max_node_chi2_difference": max(v["max_abs_node_chi2_difference_after_common_offset"]
                                                       for v in x["draw_by_draw"].values()),
                       "max_abs_Q_continuous_minus_grid": max(v["Q_continuous_minus_production"]["max_abs"]
                                                              for v in x["draw_by_draw"].values())},
        "task3_dr2_context_only": r["task3_dr2_status"]["under_this_freeze_arithmetic_context_only"],
        "budget_cpu_core_hours": led["total_cpu_core_hours"],
        "files_sha256": {name: E.sha256(E.HERE / name) for name in HASHED},
    }
    E.save("handoff_21e.json", out)
    print(RECOMMENDATION, h["max_mode_C_K8_KILL_BRIDGE_at_CPL_truths"])


if __name__ == "__main__":
    main()
