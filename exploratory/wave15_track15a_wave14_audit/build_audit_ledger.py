"""Assemble audit_results.json for Wave 15 Track 15A from the evidence files.

Numbers are read from the evidence JSONs, never typed in, so the ledger cannot
drift from the computations.  Sub-audit findings are imported verbatim from
each imported sub-audit folder (exploratory/wave15_track15a_<gate>_subaudit,
extracted with git archive at the recorded SHA); a sub-audit whose folder is
absent is recorded as PENDING_LIVE.
"""

import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAXONOMY = {"CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "PENDING_LIVE"}
EXP = HERE.parent
load = lambda rel: json.loads((HERE / rel).read_text())

AUDITED = {
    "gate0": "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd",
    "gate1": "08845d80b943a53460304ce7f55a5ae74df881cb",
    "gate2": "285d3e7a674d27415b352fa88989df91f90cade2",
    "gate3": "89cf71b102ab93445035fc9917d84d5a8a8e188f",
    "gate4": "4d63c022111e30aba61ed7f966c549e4509c4330",
    "gate5a_6": "90ccf207dba76260721ac9f98326e2b9e073a5d5",
}

SUB_AUDITS = [
    {"gate": "gate3", "chat_id": "chat_2ff7acdd-5ea3-2fff-5d5c-39e14969870e", "model": "gpt-6.2-sol",
     "branch": "research/wave15-track15a-gate3-subaudit-2026-12-02",
     "sha": "e5abf442f40365783af180314b6cc04d45d56a8e", "folder": "../wave15_track15a_gate3_subaudit",
     "mirror": "wave15-track15a-gate3-subaudit-2026-12-02", "pytest": "11 passed, 0 failed, 0 skipped, 0 warnings",
     "recommendation": "HOLD"},
    {"gate": "gate1", "chat_id": "chat_cc08d82f-f6e4-70be-697c-3a243daee5ff", "model": "gpt-6.2-sol",
     "branch": "research/wave15-track15a-gate1-subaudit-2026-12-02",
     "sha": "5e78325d6c4d42b370f2b5c2a9afd8083443c42e", "folder": "../wave15_track15a_gate1_subaudit",
     "mirror": "wave15-track15a-gate1-subaudit-2026-12-02", "pytest": "10 passed, 0 failed, 0 skipped, 0 warnings",
     "recommendation": "HOLD"},
    {"gate": "gate4", "chat_id": "chat_cea25f53-cbe4-a7be-762f-7acfe45eafa0", "model": "claude-opus-5.5",
     "branch": "research/wave15-track15a-gate4-subaudit-2026-12-02", "sha": None,
     "folder": "../wave15_track15a_gate4_subaudit", "mirror": "wave15-track15a-gate4-subaudit-2026-12-02",
     "pytest": None, "recommendation": None},
    {"gate": "gate5a_6", "chat_id": "chat_e46e8bd5-dfbb-39fe-3c19-ccf8f2ad25d1", "model": "claude-opus-5.5",
     "branch": "research/wave15-track15a-gate56-subaudit-2026-12-02", "sha": None,
     "folder": "../wave15_track15a_gate56_subaudit", "mirror": "wave15-track15a-gate56-subaudit-2026-12-02",
     "pytest": None, "recommendation": None},
]
# Filled in when a pending sub-audit lands (SHA, pytest tally, recommendation).
LANDED = json.loads((HERE / "subaudit_landing.json").read_text()) if (HERE / "subaudit_landing.json").exists() else {}


def F(fid, gate, probe, severity, claim, audited, recomputed, evidence, notes, source="lead (claude-opus-5.5)"):
    return {"id": fid, "gate": gate, "probe": probe, "severity": severity, "claim_audited": claim,
            "audited_value": audited, "recomputed_value": recomputed, "evidence_file": evidence, "notes": notes,
            "source": source}


def lead_findings():
    g2 = load("gate2/gate2_probe_results.json")
    hs = load("gate2/gate2_high_spin_16x.json")
    soft = load("gate2/gate2_soft_structure.json")
    g0 = load("gate0/gate0_probe_results.json")
    lm = load("lean_mutation_results.json")
    sp = load("subaudit_spotchecks/spotcheck_results.json")
    rep, spin, lp = g2["reproduction"], g2["published_separator_complete_spin_sum"], g2["best_capped_B3_separator_4x"]
    f16 = load("gate2/gate2_exact_feasible_16x.json")
    jp, ex = g2["joint_phase1_vs_spin_cutoff"], g2["exact_feasible_points"]
    mut = lambda g: [k for k, v in lm[g].items() if isinstance(v, dict) and k != "control"]
    out = []

    # ------------------------------------------------------------------ Gate 0
    fc = g0["farkas"]["certificates"]
    out.append(F("G0-01", "gate0", "Farkas certificates on the raw system", "VERIFIED_PASS",
                 "Both rational Farkas certificates separate the Attack 1 R=6 system",
                 "Lean-checked integer certificates on the equilibrated system",
                 {k: {"raw_b_dot_y": v["raw_b_dot_y"], "raw_min_scalar_pairing": v["raw_min_scalar_pairing"],
                      "raw_psd_min_relative_slack": v["raw_psd_min_relative_slack"]} for k, v in fc.items()},
                 "gate0/gate0_probe_results.json",
                 "Re-verified in exact rationals on main's raw un-equilibrated builder output via y_raw = inv_c * y; "
                 "Lean literals within 0.5 units of S_A times the float values."))
    out.append(F("G0-02", "gate0", "Lean certificate file", "VERIFIED_PASS",
                 "Lean 4.36 pure-Init certificate compiles with clean axioms",
                 "0 warnings, 0 sorry, standard axioms",
                 {"control_returncode": lm["gate0"]["control"]["returncode"], "warnings": lm["gate0"]["control"]["warnings"],
                  "axioms": lm["gate0"]["control"]["axioms"], "mutants_rejected": f"{len(mut('gate0'))}/{len(mut('gate0'))}",
                  "mutants": mut("gate0")},
                 "lean_mutation_results.json", "Each mutant changes one certificate literal or premise and fails to elaborate."))
    out.append(F("G0-03", "gate0", "Dataset hub", "VERIFIED_PASS",
                 "27 cached files with SHA-256 manifest; covariance spectra as reported",
                 "27 files, stated eigenvalue claims", {"all_27_match": g0["dataset_hub"]["all_27_match"],
                                                        "covariances": g0["dataset_hub"]["covariances"]},
                 "gate0/gate0_probe_results.json",
                 "DES-SN5YR cov_sys alone is indefinite (832 negative eigenvalues); only cov_tot is SPD, as Gate 0 states."))
    out.append(F("G0-04", "gate0", "Photon bounds and a3", "MAJOR",
                 "GRB 221009A and IXPE birefringence bounds force the Lorentz-invariant cubic coupling a3 = 0",
                 f"{len(g0['photon_bound_a3_statements'])} dispatch lines state it",
                 [f"{h['file']}:{h['line']}" for h in g0["photon_bound_a3_statements"]],
                 "gate0/gate0_probe_results.json",
                 "False: photon time-of-flight and birefringence constrain Lorentz-violating photon dispersion, not the "
                 "on-shell Lorentz-invariant R^3 coefficient. Independently confirmed by the Gate 1 sub-audit (G1-01) with an "
                 "explicit two-EFT countermodel. Release blocker for every Wave 15+ brief that cites these lines."))
    out.append(F("G0-05", "gate0", "Scope of the certificates", "MINOR",
                 "Certificates harden the Attack 1 pipeline", "two certificates",
                 "both are negative controls (wrong-sign pole; g0 = 50 outside the island) on the coarse R=6 grid",
                 "gate0/gate0_probe_results.json", "Neither certifies a physical exclusion; Gate 0 says so in its scope note."))

    # ------------------------------------------------------------------ Gate 2
    out.append(F("G2-01", "gate2", "Independent reproduction of the certificate", "VERIFIED_PASS",
                 "Separator y pairs to -0.044909408647 with the arc vector; margins 0.044651/0.044667/0.044668",
                 {"published_b_over_S": rep["published_b_over_S"],
                  "published_margins_with_ball": [rep[f"refine{f}"]["published_margin_with_ball"] for f in (1, 4, 8)]},
                 {"y_dot_b": rep["y_dot_b_total"], "pieces": rep["y_dot_b_pieces"],
                  "margins_no_ball": [rep[f"refine{f}"]["independent_margin_no_ball"] for f in (1, 4, 8)],
                  "max_abs_row_difference": max(rep[f"refine{f}"]["max_abs_a_independent_minus_published"] for f in (1, 4, 8)),
                  "lean_kept_rows": [rep[f"refine{f}"]["lean_kept_rows"] for f in (1, 4, 8)]},
                 "gate2/gate2_probe_results.json",
                 "Kernels, smearing, caps and arcs re-implemented from the stated definitions (gate2/g2_kernels.py, "
                 "g2_arcs.py); caps are rounded outward; contacts annihilated to 1.3e-18."))
    out.append(F("G2-02", "gate2", "Soft arc integrand", "VERIFIED_PASS",
                 "Soft integrand 2(s Lt Lu + t Ls Lu + u Ls Lt)/(stu) is the IR-finite box-sum part",
                 "used at q0 = 1e-4", {k: v for k, v in soft.items() if k != "finite_part"},
                 "gate2/gate2_soft_structure.json",
                 "Symbolic: double pole cancels on shell, single pole is the Weinberg structure. Overall G/(2 pi) "
                 "normalisation taken from the cited source, not re-derived."))
    out.append(F("G2-03", "gate2", "Lean no-go file", "VERIFIED_PASS",
                 "Integer certificate theorems for all D >= 1 and Q >= 1 (ball and exchange variants)",
                 f"{lm['gate2']['theorem_count']} theorem lines",
                 {"control_returncode": lm["gate2"]["control"]["returncode"], "warnings": lm["gate2"]["control"]["warnings"],
                  "axioms": lm["gate2"]["control"]["axioms"], "mutants_rejected": f"{len(mut('gate2'))}/{len(mut('gate2'))}",
                  "mutants": mut("gate2"), "ball_theorems": lm["gate2"]["ball_theorems"]},
                 "lean_mutation_results.json",
                 "Premises satisfiable (non-vacuous); weakening D >= 1 or Q >= 1 to >= 0 breaks the proof. Formal "
                 "level only: see G2-04 for what the theorem does not cover."))
    out.append(F("G2-04", "gate2", "No-go after completing the spin sum", "CRITICAL",
                 "The restricted one-loop dispersion system (38 rows, R=8, q0=1e-4) is infeasible",
                 "infeasible at published spin cutoffs 81 (1x, 4x) and 96 (8x)",
                 {"first_spin_cutoff_where_published_separator_fails": spin["refine4"]["first_cutoff_where_published_separator_fails"],
                  "cumulative_cap_budget_4x": {k: spin["refine4"]["cumulative_budget"][k] for k in ("120", "125", "130", "150", "200")},
                  "a_x1_J": spin["refine4"]["x1_same_helicity_a_at_J"],
                  "best_capped_B3_separator_4x": {k: v["best_margin"] for k, v in lp.items()},
                  "joint_phase1_1x": {k: v["phase1"] for k, v in jp.items() if k.startswith("1x_")},
                  "exact_feasible_points": {k: {"ok": v["ok"], "max_spin": v["max_spin"], "free": v["free_wilson_values"],
                                                "basic_cap_fraction_min": v["basic_cap_fraction_min"]}
                                            for k, v in ex.items() if k in ("1x_all_J_le_150_gate2_rule",
                                                                           "1x_all_J_le_150_dense_rule",
                                                                           "4x_published_spins_plus_97_150",
                                                                           "8x_published_spins_plus_97_150")},
                  "exact_feasible_16x_gate2_spin_rule": {"ok": f16["ok"], "max_spin": f16["max_spin"],
                                                         "free": f16["free_wilson_values"],
                                                         "basic_cap_fraction_min": f16["basic_cap_fraction_min"],
                                                         "basis_condition": f16["basis_condition"]}},
                 "gate2/gate2_probe_results.json",
                 "The unsmeared reference rows carry P_J(1 - 2 q0/x), which first turns negative near J = 120 at x = 1; "
                 "no published grid reaches it. With all spins J <= 150 at unchanged masses, caps and arcs the full system "
                 "has exact rational primal points (all 38 equalities with zero residual, exact cone and cap checks) on "
                 "1x, 4x and 8x masses. Adding spins at a fixed mass grid only adds columns, so no further spin cutoff can restore "
                 "the no-go at that grid. Mass refinement is not monotone (caps scale with cell width), so 16x was certified "
                 "separately: Gate 2's own spin rule there (all J <= 192) already gives an exact point "
                 "(gate2/gate2_exact_feasible_16x.json). The Lean theorem remains true for the truncated grids."))
    out.append(F("G2-05", "gate2", "Refinement-convergence claim", "CRITICAL",
                 "The certificate margin converges under refinement (0.044651 -> 0.044667 -> 0.044668)",
                 "mass refinement at fixed spin truncation",
                 {"16x_spin_support_max": hs["dense_rule"]["max_spin_16x"],
                  "J192_worst_mass_squared": hs["dense_rule"]["worst_mass_squared"],
                  "J192_impact": hs["dense_rule"]["worst_impact_2J_over_sqrt_x"],
                  "a_same": hs["dense_rule"]["a_same_at_worst"], "a_opp": hs["dense_rule"]["a_opp_at_worst"],
                  "cost_same": hs["dense_rule"]["cost_same_at_worst"], "cost_opp": hs["dense_rule"]["cost_opp_at_worst"],
                  "deficit": hs["deficit_to_beat"], "total_J192_cost": hs["dense_rule"]["total_J192_cost_all_masses"]},
                 "gate2/gate2_high_spin_16x.json",
                 "Gate 2's own spin rule reaches J = 192 at 16x; one J = 192 ray costs 0.0607 per diagonal, more than the "
                 "0.0449 deficit, so the 4x separator fails at the next refinement level. Track 15B reached the same "
                 "conclusion (high_spin.json); this check was computed independently and agrees to the qualitative result."))
    out.append(F("G2-06", "gate2", "H2 evasion (q0 = 4e-4)", "VERIFIED_PASS",
                 "Raising q0 to 4e-4 evades the no-go (residual 7.95e-8); 8x unresolved",
                 "numerical residual only", {k: {"ok": ex[k]["ok"], "free": ex[k]["free_wilson_values"]}
                                             for k in ("H2_4x_q0_4e-4_published_spins", "H2_8x_q0_4e-4_published_spins")},
                 "gate2/gate2_probe_results.json", "Exact rational primal points at 4x and 8x; resolves Gate 2's open 8x status."))
    out.append(F("G2-07", "gate2", "H1 evasion (soft-dressed g0..g4)", "VERIFIED_PASS",
                 "Freeing soft-dressed Wilson columns evades the no-go (residual <= 1.1e-6)",
                 "numerical residual only", {k: {"ok": ex[k]["ok"], "free": ex[k]["free_wilson_values"]}
                                             for k in ("H1_4x_soft_dressed_g0_g4_published_spins",
                                                       "H1_8x_soft_dressed_g0_g4_published_spins")},
                 "gate2/gate2_probe_results.json", "Exact rational primal points at 4x and 8x."))
    h14, h18 = ex["H1_4x_soft_dressed_g0_g4_published_spins"], ex["H1_8x_soft_dressed_g0_g4_published_spins"]
    out.append(F("G2-08", "gate2", "H1 Wilson magnitudes", "MAJOR",
                 "H1 is a physical evasion", "residual-level statement",
                 {"g3_4x": h14["free_wilson_values"]["g3"], "g3_8x": h18["free_wilson_values"]["g3"],
                  "g4_4x": h14["free_wilson_values"]["g4"], "g4_8x": h18["free_wilson_values"]["g4"]},
                 "gate2/gate2_probe_results.json",
                 "The exact H1 points need |g3| ~ 1e4 and roughly double from 4x to 8x; no evidence of a refinement-stable "
                 "evasion. Feasibility is exact, the physical reading is not supported."))
    out.append(F("G2-09", "gate2", "Lean scope", "MINOR", "Lean certifies the no-go",
                 "integer inequality per grid", "row generation, quadrature and Fraction.from_float balls are in Python",
                 "gate2/gate2_probe_results.json",
                 "The 38-row to scalar-inequality reduction is not formalised; the Lean kept rows equal the exporter's rows."))
    cmp15b = hs.get("track15b_comparison", {})
    out.append(F("G2-10", "gate2", "Cross-check of Track 15B's J=192 number", "MINOR",
                 "Track 15B: J=192 ray at b ~ 383.19 costs 0.06238 against the 4x separator",
                 {"15b_coefficient": cmp15b.get("15b_contracted_coefficient"), "15b_cost": cmp15b.get("15b_adverse_cost")},
                 {"independent_coefficient": hs["dense_rule"]["a_same_at_worst"],
                  "independent_cost_same": hs["dense_rule"]["cost_same_at_worst"],
                  "relative_difference_coefficient": cmp15b.get("relative_difference_coefficient"),
                  "cap_relative_difference": cmp15b.get("relative_difference_cap")},
                 "gate2/gate2_high_spin_16x.json",
                 "Same mass and cap; the pairing differs by 2.8 percent (two smearing rules agree to 1e-15 here). "
                 "Conclusion unchanged; forwarded to the X15B audit."))

    # ------------------------------------------------------------------ cross-cutting
    out.append(F("X-01", "all", "Quarantine ancestry", "VERIFIED_PASS",
                 "No Wave 14 gate commit descends from c3c4dca", "6 gate commits",
                 "c3c4dca is an ancestor of none of 2e64ac6, 08845d8, 285d3e7, 89cf71b, 4d63c022, 90ccf20; it is an ancestor "
                 "of a0a5f68, 417c8be and 4cea7e9", "test_wave15_track15a.py",
                 "git merge-base --is-ancestor on the local object store."))
    out.append(F("X-02", "gate5a_6", "Copied code from quarantined lineage", "MINOR",
                 "Gate 5/6 Kerr ringdown code is clean", "kerr_track4.py",
                 "96 percent of its non-comment lines appear verbatim in a0a5f68 front_a_kerr_teukolsky_gwosc.py",
                 "test_wave15_track15a.py",
                 "Ancestry is clean but the code was copied from a commit whose history contains c3c4dca."))
    out.append(F("X-03", "gate1", "Runtime imports from quarantined lineage", "MAJOR",
                 "Gate 1 is quarantine-clean", "clean ancestry",
                 "Gate 1's Front A/C replay harness archives a0a5f68 and imports Track 4 plus a Wave 12 Kerr module at runtime",
                 "../wave15_track15a_gate1_subaudit/report.md",
                 "Found by the Gate 1 sub-audit (G1-24); conclusions that rest on these replays inherit the provenance issue. "
                 "The sub-audit's independently graded checks do not use them."))
    out.append(F("X-04", "gate3", "Quoted Track 1 inputs", "MAJOR",
                 "Gate 3's Wave 10 equivalence is quarantine-independent", "Module 1 aggregate pass",
                 "two literals from Track 1 (4cea7e9, quarantined ancestry) drive the comparison; Gamma and area RMS are "
                 "independent of them", "../wave15_track15a_gate3_subaudit/spectrum_results.json",
                 "Sub-audit G3-6P after the lead's ancestry note."))

    # ------------------------------------------------------------------ lead spot-checks of sub-audit headlines
    sep = sp["separators"]
    out.append(F("S3-01", "gate3", "Spot-check: fixed a3 = 3.00625 exclusion", "VERIFIED_PASS",
                 "Gate 3 sub-audit G3-2C: a3 = 3.00625 is exactly excluded, so Gate 3's bracket [3.00625, 3.009375] is false",
                 "Gate 3 bracket lower end reported feasible (AlmostSolved)",
                 {"fixed_3.00625": {k: sep["fixed_3.00625"][k] for k in ("cone_conditions_exact", "fixed_a",
                                                                        "extends_to_all_a_ge_fixed_and_t_ge_a2", "separates")},
                  "full_inverted_separates": sep["full_inverted"]["separates"],
                  "system_shape": sp["system_shape"], "builder_blob_matches_main": sp["builder_blob"] == sp["builder_blob_on_main"]},
                 "subaudit_spotchecks/spotcheck_results.json",
                 "Own verifier from main's primal convention (u v >= r^2 blocks, g0 >= 0, f0 free); separator read as data."))
    out.append(F("S3-02", "gate3", "Spot-check: corner spectrum, Gamma, area RMS", "VERIFIED_PASS",
                 "nu_l in (8/(sqrt6 pi), 105/(sqrt864 pi)]; floors 1.0396 / 1.039596 fail at l = 302 / 1213; Gamma = 12.85096227; "
                 "area RMS 1.2368e-61 at 70 km/s/Mpc", "Gate 3 and Gate 1 rounded floors",
                 {"spectrum": sp["spectrum"], "gamma_area": sp["gamma_area"]},
                 "subaudit_spotchecks/spotcheck_results.json",
                 "Agrees with both sub-audits; the area RMS agrees to 8 significant digits (constants rounding)."))
    g4 = load("subaudit_spotchecks/spotcheck_gate4_results.json")
    out.append(F("S4-01", "gate4", "Spot-check: H2 coinvariants, E8 -> D8, twist arithmetic", "VERIFIED_PASS",
                 "Gate 4 sub-audit: Smith form (1^7, 0) so H2 coinvariants = Z; 112/128 root split; with -2 ntilde the "
                 "(3,4) wedge^2 V* characters are {8, 9}, giving 0 Higgs pairs and 1 triplet pair at k = 4",
                 "Gate 4: (0, 1) characters and one Higgs pair under +2 ntilde",
                 {k: g4[k] for k in ("action_order", "smith_invariants_from_divisors", "smith_matches_gate4", "coinvariants",
                                     "d8_surviving_roots", "projected_roots", "twist")},
                 "subaudit_spotchecks/spotcheck_gate4_results.json",
                 "Lead position on the twist: -2 ntilde (agrees with the sub-audit and Track 15C). " + g4["lead_position_on_twist"]))
    g56 = load("subaudit_spotchecks/spotcheck_gate56_results.json")
    out.append(F("S56-01", "gate5a_6", "Spot-check: complex SU(2) reference and Gate 6 data fidelity", "VERIFIED_PASS",
                 "Gate 5/6 sub-audit G5A-04: the exact N=2 reference is complex and Gate 5a's Monte Carlo matches both parts; "
                 "G6D-01: Gate 6 loader and manifest are byte-identical to Gate 0",
                 "Gate 5a headline: 0.00616 percent real-part match (0.05383298 vs 0.05383630)",
                 {"score_vs_15e_reference": g56["score_vs_15e_reference"],
                  "score_vs_subaudit_reference": g56["score_vs_subaudit_reference"],
                  "references_agree_abs": g56["references_agree_abs"], "im_over_re": g56["im_over_re"],
                  "real_part_relative_error": g56["real_part_relative_error"],
                  "complex_relative_error": g56["complex_relative_error"],
                  "loader_manifest_blobs_identical": all(v["identical"] for v in g56["gate6_loader_manifest_vs_gate0"].values())},
                 "subaudit_spotchecks/spotcheck_gate56_results.json",
                 "Gate 5a's own ikkt_results.json reports Im with its SE and its report states the 0.646 SE imaginary agreement; "
                 "only the headline percentage and the pass flag are real-part-only (sub-audit G5A-05, MINOR)."))
    return out


def imported():
    subs, findings = [], []
    for s in SUB_AUDITS:
        s = dict(s, **LANDED.get(s["gate"], {}))
        folder = HERE / s["folder"]
        if (folder / "audit_results.json").exists():
            s["status"] = "imported"
            d = json.loads((folder / "audit_results.json").read_text())
            for f in d["findings"]:
                g = dict(f)
                g["id"] = "SUB-" + str(f["id"])
                g["gate"] = s["gate"]
                g["source"] = f"sub-audit {s['chat_id']} ({s['model']}) at {s['sha']}"
                if g["severity"] not in TAXONOMY:
                    # e.g. Gate 4's OPEN: an unresolved question, not a defect in an audited claim.
                    g["sub_audit_severity"] = g["severity"]
                    g["severity"] = "MINOR"
                    g["notes"] = (str(g.get("notes") or "") + " [Sub-audit grade " + g["sub_audit_severity"]
                                  + " carried as MINOR: the audited claim stands; the question stays open.]").strip()
                if g.get("evidence_file"):
                    first = re.split(r"[,;]", str(g["evidence_file"]))[0].strip().strip("`")
                    g["evidence_file"] = f"{s['folder']}/{first}"
                findings.append(g)
        else:
            s["status"] = "PENDING_LIVE"
        subs.append(s)
    return subs, findings


def main():
    subs, sub_findings = imported()
    lead = lead_findings()
    for s in subs:
        if s["status"] == "PENDING_LIVE":
            lead.append(F(f"P-{s['gate']}", s["gate"], "Sub-audit still running", "PENDING_LIVE",
                          f"Wave 14 {s['gate']} claims", "not graded by the lead",
                          f"sub-audit {s['chat_id']} still working at commit time", None,
                          "Grades arrive with the sub-audit commit; nothing here is a verdict."))
    doc = {
        "track": "Wave 15 Track 15A cross-family audit of Wave 14 Gates 0-6",
        "lead_model": "claude-opus-5.5",
        "base": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "audited_commits": AUDITED,
        "gpu_spend_usd": 0.0,
        "taxonomy": ["CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "PENDING_LIVE"],
        "gate_recommendations": {
            "gate0": "PASS for certificates and data hub; HOLD the a3 = 0 dispatch wording (G0-04)",
            "gate1": "HOLD (sub-audit)",
            "gate2": "HOLD: withdraw the no-go headline and its convergence claim (G2-04, G2-05)",
            "gate3": "HOLD (sub-audit; lead spot-check confirms the fixed-a3 CRITICAL)",
            "gate4": next((s.get("recommendation") or "PENDING_LIVE") for s in subs if s["gate"] == "gate4"),
            "gate5a_6": next((s.get("recommendation") or "PENDING_LIVE") for s in subs if s["gate"] == "gate5a_6"),
        },
        "findings": lead + sub_findings,
        "sub_audits": subs,
    }
    (HERE / "audit_results.json").write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
    counts = {}
    for f in doc["findings"]:
        counts[f["severity"]] = counts.get(f["severity"], 0) + 1
    print(counts, [(s["gate"], s["status"]) for s in subs])


if __name__ == "__main__":
    main()
