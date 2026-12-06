"""X24M verdict: every grade is computed here from the committed results files (erratum 51).

facts()   reads results/*.json into one flat dict of measured or read inputs;
compute() turns facts into grades, the route grade, the pilot/C5/Link 1 verdicts, the next
          computation and the two-strike recommendation (pure function: the tests flip inputs);
handoff() serializes the headline fields; findings_tsv() renders findings.tsv from the grades.
Usage: python3 -B verdict_x24m.py   (writes results/verdict.json, wave24_handoff.json, findings.tsv)
"""
from fractions import Fraction as Q
import hashlib
import json

import common as c

# t13-channel a3 residue in config D, Res = [24]^2 <13>^2 [12]^2 [14]^2 over t13: P = 8 - 2.
RESIDUE_BRACKETS = {"[24]": 2, "<13>": 2, "[12]": 2, "[14]": 2}
C1_NEW_EQUATIONS = 1          # C1 is one fixed-weight row
G0_CORE_HOURS = 1.0           # cap for the recommended gate
PILOT_A_CORE_HOURS = [6, 12]  # the graviton-photon pilot, only after G0 passes
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "OPEN", "VERIFIED_PASS")
HASHED = ("results/probe2_summary.json", "results/dressed_exact.json", "results/controls.json",
          "results/c5_audit.json", "results/prereg_f09.json", "results/unknown_count.json",
          "results/probe5_hygiene.json", "results/literature.json", "results/inputs_24m.json")


def facts():
    r = {k: c.read_json(f"results/{k}.json") for k in
         ("probe2_summary", "controls", "c5_audit", "prereg_f09", "unknown_count", "probe5_hygiene",
          "literature", "inputs_24m", "dressed_exact")}
    p2, ctl, c5, f09, uc, p5, lit, m = (r["probe2_summary"], r["controls"], r["c5_audit"], r["prereg_f09"],
                                        r["unknown_count"], r["probe5_hygiene"], r["literature"],
                                        r["inputs_24m"])
    ri = p2["route_inputs"]
    cols = p2["columns"]
    contacts = [k for k in cols if not k.startswith("a3_")]
    a3cols = [k for k in cols if k.startswith("a3_")]
    tail = p2["truncation"]
    ledger = c.read_json("cpu_ledger.json")
    adv = c5["adversary_summary"]
    return {
        # probe 2
        "new_contacts": ri["new_contacts"],
        "contact_bare_zero": sum(cols[k]["bare_C1_exact"] == "0" for k in contacts),
        "a3_bare_zero": all(cols[k]["bare_C1_exact"] == "0" for k in a3cols),
        "universal_B_nonzero": ri["universal_B_nonzero"],
        "certified_remainder_independent_nonzero": ri["certified_remainder_independent_nonzero"],
        "a3_B_nonzero": ri["a3_B_nonzero_remainder_independent"],
        "soft_zero_inside_window_any": any(cols[k]["soft_zero_inside_window"] for k in cols),
        "nonzero_on_every_piece": ri["soft_columns_nonzero_on_every_piece"],
        "B_ratio_abs_range": ri["B_ratio_abs_range"],
        "tail_bare_nonzero": sum(Q(v["bare_C1"]) != 0 for v in tail.values()),
        "tail_ratio_ranges": {k: v["ratio_to_a3_ell_response"] for k, v in tail.items()},
        "tail_bare_exact": {k: v["bare_C1"] for k, v in tail.items()},
        "smearing_moments": p2["checks"]["smearing_moments"],
        "exact_B_inside_enclosures": p2["checks"]["exact_B_inside_every_enclosure"],
        # probe 3 controls
        "controls_agree": all(ctl["agreement_with_24M"].values()),
        "negative_controls": all(ctl["negative_controls"].values()),
        "bkz_612": ctl["bkz_612_coefficient"], "corrected_column": ctl["corrected_column"],
        "soft_z4": ctl["soft_z4"]["coefficient"] if isinstance(ctl["soft_z4"], dict) else ctl["soft_z4"],
        "n8_sample": [ctl["n8_sample"]["corner_agree"], ctl["n8_sample"]["corner_checks"]],
        "gr_sources_zero": all(v == "0" for v in ctl["c1_gr_sources"].values()),
        "bare_contacts_zero_controls": all(v == "0" for v in ctl["c1_bare_contacts"].values()),
        # C5
        "c5_records": [c5["replay"]["git"]["n_records"], c5["replay"]["archive"]["n_records"]],
        "c5_mismatches": c5["replay"]["git"]["n_mismatches"] + c5["replay"]["archive"]["n_mismatches"],
        "c5_replays_reproduce": c5["replays_reproduce"],
        "c5_f06_f07": [c5["replay"]["cross_env"]["F06_F07_byte_only_replay_benchmark_identical"],
                       c5["replay"]["cross_env"]["F06_F07_commit_backed_replay_benchmark_lost_in_archive"]],
        "c5_adversary_cases": adv["cases"], "c5_adversary_evaluations": adv["evaluations"],
        "c5_critical_deviations": len(adv["critical_outside_sound"]), "c5_crashes": len(adv["crashes"]),
        "c5_predictions_met": adv["predictions_met"],
        "c5_noncritical": adv["noncritical_outside_sound"],
        "c5_duplicate_key_pass": any(x.startswith("A14_") for x in adv["noncritical_outside_sound"]),
        "c5_duplicate_id_outcome": c5["duplicate_id"]["outcome"],
        "c5_x24j_all_fixed": c5["x24j_all_fixed"],
        # F09
        "verdict_absent_at_gate": f09["verdict_absent_at_gate"],
        "verdict_changed_after_measurements": f09["verdict_changed_after_measurements"],
        "verdict_effect": f09["verdict_effect_on_measured_data"],
        "edit_disclosed": f09["D14_discloses_post_measurement_edit"],
        # probe 4
        "four_photon_contacts": [uc["unknowns"]["new_four_photon_contacts_P_le_12"],
                                 uc["unknowns"]["new_four_photon_contacts_P_le_16"]],
        "mixed_contacts": [uc["unknowns"]["new_graviton_photon_contacts_P_le_12"],
                           uc["unknowns"]["new_graviton_photon_contacts_P_le_16"]],
        "validation_counts_ok": [uc["validation_four_photon"]["P4"], uc["validation_four_photon"]["P6"]]
        == uc["validation_four_photon"]["expected_P4_P6"],
        "three_point_parity_even": uc["unknowns"]["three_point_parity_even"],
        "mixed_rows_contain_g_k": uc["unknowns"]["mixed_rows_contain_MHV_g_k"],
        "a3_residue_D_nonzero": all(x["Res_nonzero"] and x["glued_over_Res_is_one"] for x in uc["a3_residue_D"]),
        "a3_exchange_P": sum(RESIDUE_BRACKETS.values()) - 2,
        "min_contact_P_D": uc["configs"]["D_gamma+-_h++"]["minimal_P"],
        "literature_lists_min_kappa3_in_D": lit["mixed_table_lists_min_kappa3_in_config_D"],
        "n_papers_verified": lit["n_verified"],
        "f04": lit["f04_source_facts"],
        "f08": lit["f08_source_facts"],
        # probe 5
        "hygiene_all_pass": p5["all_pass"],
        "pytest_24m": p5["jobs"]["pytest_24m"]["counts"],
        "lean_24m": p5["jobs"]["lean_24m"]["committed_status"],
        "ledger_24m_complete": p5["ledger_24m"]["every_output_has_producer_row"],
        "ledger_24m_core_seconds": p5["ledger_24m"]["total_core_seconds"],
        # 24M claims
        "m24": {k: m[k] for k in ("pilot", "pilot_gates", "link1", "link1_grades", "c5_v2_2", "counts",
                                  "n3_text_mentions_tail", "n3_code_mentions_tail",
                                  "counting_prose_requires_tail_bound", "circular_control_self_supplied_literal",
                                  "n2_inputs_read_from_cut_inventory",
                                  "pilot_report_says_no_structural_failure", "verdict_failure_labels")},
        # own budget
        "cpu_core_seconds_before_release": round(sum(r["core_seconds"] for r in ledger["jobs"]
                                                     if r["part"] != "release"), 6),
        "cpu_probe2_core_seconds": ledger["by_part"].get("probe2", 0.0),
    }


def route_grade(f):
    nonzero_cols = f["universal_B_nonzero"]
    same_order = f["a3_bare_zero"] and f["a3_B_nonzero"] and f["contact_bare_zero"] == f["new_contacts"]
    if nonzero_cols == 0 and f["tail_bare_nonzero"] == 0:
        return "NOT-OBSTRUCTED"
    if f["certified_remainder_independent_nonzero"] >= 1 and same_order and f["nonzero_on_every_piece"]:
        return "STRUCTURALLY-OBSTRUCTED"
    return "UNDECIDED"


def dimension_count(f):
    need_universal = f["universal_B_nonzero"] + 1
    need_certified = f["certified_remainder_independent_nonzero"] + 1
    return {
        "new_equations_from_C1": C1_NEW_EQUATIONS,
        "dressed_contact_columns_nonzero_universal": f["universal_B_nonzero"],
        "dressed_contact_columns_nonzero_certified_remainder_independent": f["certified_remainder_independent_nonzero"],
        "equations_needed_to_isolate_a3": need_universal,
        "equations_needed_lower_bound_certified": need_certified,
        "deficit": need_universal - C1_NEW_EQUATIONS,
        "tail_contacts_entering_bare_at_d9": f["tail_bare_nonzero"],
        "finite_row_set_suffices_without_tail_bound": f["tail_bare_nonzero"] == 0,
    }


def f04_grade(f):
    s = f["f04"]
    if not s["cut_inventory_matches_source"]:
        return "MISCHARACTERIZED"
    have = (s["dunbar_single_minus_full_finite_given"] or s["abreu_one_loop_R3_insertion_given"]
            or s["fernandez_R3_inserted_finite_parts_given"] or s["cheap_derivation_found"])
    return "DATA-OBTAINABLE" if have else "DATA-GAP-CONFIRMED"


def grades(f, route):
    obstructed = route == "STRUCTURALLY-OBSTRUCTED"
    g = {}
    if not (f["controls_agree"] and f["negative_controls"]):
        g["F01"] = "MAJOR"
    else:   # 24M's own circular zero-slice control returns True from a literal it supplies itself
        g["F01"] = "MINOR" if f["m24"]["circular_control_self_supplied_literal"] else "VERIFIED_PASS"
    g["F02"] = "VERIFIED_PASS" if f["n8_sample"][0] == f["n8_sample"][1] > 0 else "MAJOR"
    g["F03"] = ("VERIFIED_PASS" if f["gr_sources_zero"] and f["bare_contacts_zero_controls"]
                and f["contact_bare_zero"] == f["new_contacts"] else "MAJOR")
    g["F04"] = "OPEN" if f04_grade(f) == "DATA-GAP-CONFIRMED" else "MAJOR"
    g["F05"] = "VERIFIED_PASS" if obstructed else "OPEN"
    c5ok = (f["c5_replays_reproduce"] and f["c5_mismatches"] == 0 and f["c5_f06_f07"] == [21, 21])
    g["F06"] = "VERIFIED_PASS" if c5ok and f["c5_critical_deviations"] == 0 else "MAJOR"
    g["F07"] = "VERIFIED_PASS" if c5ok and f["c5_crashes"] == 0 else "MAJOR"
    g["F08"] = "MINOR" if any(f["f08"].values()) else "OPEN"
    if not f["verdict_changed_after_measurements"]:
        g["F09"] = "MINOR"
    else:
        g["F09"] = "MINOR" if f["verdict_effect"] == "none" else "MAJOR"
    g["X01"] = ("MAJOR" if obstructed and f["m24"]["pilot_gates"]["N2"] == "FAIL-data"
                and f["m24"]["pilot_report_says_no_structural_failure"] else "VERIFIED_PASS")
    g["X02"] = ("MAJOR" if f["tail_bare_nonzero"] > 0 and not f["m24"]["n3_text_mentions_tail"]
                and not f["m24"]["n3_code_mentions_tail"] else "VERIFIED_PASS")
    g["X03"] = ("MINOR" if obstructed and f["m24"]["n2_inputs_read_from_cut_inventory"]
                and f["m24"]["pilot_gates"]["N3"] == "NOT-RUN" else "VERIFIED_PASS")
    g["X04"] = ("MINOR" if f["verdict_changed_after_measurements"] and not f["edit_disclosed"]
                else "VERIFIED_PASS")
    g["X05"] = "MINOR" if f["c5_duplicate_key_pass"] else "VERIFIED_PASS"
    g["X06"] = "MINOR" if f["c5_duplicate_id_outcome"] == "SILENT_OVERWRITE" else "VERIFIED_PASS"
    g["X07"] = "OPEN" if f["a3_residue_D_nonzero"] and not f["literature_lists_min_kappa3_in_D"] else "VERIFIED_PASS"
    g["X08"] = "VERIFIED_PASS" if f["hygiene_all_pass"] and f["ledger_24m_complete"] else "MINOR"
    return g


def c5_verdict(f):
    ok = (f["c5_replays_reproduce"] and f["c5_mismatches"] == 0 and f["c5_critical_deviations"] == 0
          and f["c5_crashes"] == 0 and f["c5_x24j_all_fixed"] and f["c5_adversary_cases"] >= 10)
    return "READY" if ok else "NOT-READY"


def compute(f):
    route = route_grade(f)
    obstructed = route == "STRUCTURALLY-OBSTRUCTED"
    g = grades(f, route)
    tally = {s: sum(v == s for v in g.values()) for s in SEVERITIES}
    base = f["m24"]["pilot"]
    pilot = ("AMENDED", "PILOT-FAIL [N2-data; N3-structural (certified)]") if obstructed else ("CONFIRMED", base)
    l1 = f["m24"]["link1_grades"]
    link1_same = (f["m24"]["link1"] == "LINK1-CONDITIONAL" and l1["L1-g"] == "OPEN"
                  and l1["L1-d"] == "CONDITIONAL")
    separable = f["a3_residue_D_nonzero"] and f["a3_exchange_P"] < f["min_contact_P_D"]
    if separable:
        nxt = {"computation": "graviton-photon G0 gate", "cost_core_hours_max": G0_CORE_HOURS, "remote_usd": 0,
               "gate": ("Fix the normalization of the minimal-coupling x kappa_3 t13 residue in "
                        "gamma+ gamma- h+ h+ against 2510.12138 Eqs. (2.1)-(2.4) and resolve X07 (the "
                        "residue's nonvanishing is already exact); "
                        "then an exact tail-free a3 functional on the mixed rows that annihilates every "
                        "local contact at P >= 8 (the whole tower, not a truncation), keeps a3 with a "
                        "certified nonzero coefficient, and has a frozen finite-IR prescription; count "
                        "unknowns against independent constraints (erratum 65) with no box derived at "
                        "a3 = 0. PASS only if equations >= surviving unknowns + 1."),
               "on_pass": f"pilot (a): graviton-photon rows, {PILOT_A_CORE_HOURS[0]}-{PILOT_A_CORE_HOURS[1]} core-hours",
               "on_fail": "HOLD (d)"}
    else:
        nxt = {"computation": "HOLD", "cost_core_hours_max": 0, "remote_usd": 0, "gate": None,
               "on_pass": None, "on_fail": None}
    ranking = (["(a) graviton-photon rows, gated by G0", "(d) HOLD with reopen conditions",
                "(c) L1-d finite parts (blocked)", "(b) narrow 24M rerun (not justified)"]
               if obstructed else
               ["(b) narrow 24M rerun", "(a) graviton-photon rows, gated by G0", "(d) HOLD", "(c) L1-d (blocked)"])
    strikes = [{"track": "24H", "outcome": "linear functional: structural rank failure", "strike": True},
               {"track": "24J", "outcome": "four rows: design obstruction (erratum 65)", "strike": False},
               {"track": "24M", "outcome": ("one-loop nonmaximal row: structural obstruction certified by X24M"
                                            if obstructed else "one-loop nonmaximal row: data gap only"),
                "strike": obstructed}]
    n_strikes = sum(s["strike"] for s in strikes)
    two_strike = {"strikes": strikes, "count": n_strikes,
                  "recommendation": ("RECOMMEND-CLOSE-SCOPED" if n_strikes >= 2 else "DO-NOT-CLOSE"),
                  "scope": ("the a3 entry of L1-g via four-graviton finite-IR single-row or linear-functional "
                            "routes in the 24E finite-transfer scheme; graviton-photon and multi-row routes "
                            "with tail control stay open"),
                  "decision": "Gate ii: the user decides; the auditor only recommends"}
    return {
        "grades": g, "tally": tally,
        "f04_three_way": f04_grade(f),
        "route": {"grade": route, "scope": ("C1 and any single fixed-weight finite-IR nonmaximal four-graviton "
                                            "row of this class (24E ln E window, universal soft dressing)"),
                  "dimension_count": dimension_count(f)},
        "pilot": {"verdict": pilot[0], "label": pilot[1], "base_24m": base},
        "c5": {"grade": c5_verdict(f), "scope": "N=8 MHV slice"},
        "link1": {"verdict": "CONFIRMED" if link1_same else "AMENDED", "status": f["m24"]["link1"],
                  "grades": l1},
        "graviton_photon_unknowns": {
            "four_photon_contacts_P_le_12_16": f["four_photon_contacts"],
            "mixed_contacts_P_le_12_16": f["mixed_contacts"],
            "three_point_parity_even": f["three_point_parity_even"],
            "shared_island_coordinate": "a3 only (mixed rows contain no MHV g_k)" if not f["mixed_rows_contain_g_k"]
            else "a3 and g_k",
            "a3_exchange_P": f["a3_exchange_P"], "min_local_contact_P_config_D": f["min_contact_P_D"],
            "a3_separable_in_principle": separable},
        "next": nxt, "ranking": ranking, "two_strike": two_strike,
    }


def sha(rel):
    return hashlib.sha256((c.ROOT / rel).read_bytes()).hexdigest()


def handoff(f, v):
    return {
        "schema": 1, "track": "X24M", "audits": "24M", "audited_commit": c.C24M["cpu"],
        "base": c.BASE, "branch": c.BRANCH, "push": False, "pull_request": False, "remote_spend_usd": 0,
        "grades": v["grades"], "tally": v["tally"], "f04_three_way": v["f04_three_way"],
        "route_grade": v["route"]["grade"], "route_scope": v["route"]["scope"],
        "dimension_count": v["route"]["dimension_count"],
        "pilot_verdict": v["pilot"]["verdict"], "pilot_label": v["pilot"]["label"],
        "c5_v2_2": v["c5"]["grade"], "link1_verdict": v["link1"]["verdict"], "link1_status": v["link1"]["status"],
        "graviton_photon_unknowns": v["graviton_photon_unknowns"], "next_computation": v["next"],
        "ranking": v["ranking"], "two_strike_recommendation": v["two_strike"]["recommendation"],
        "two_strike_count": v["two_strike"]["count"],
        "headline": {
            "dressed_columns_nonzero": f["universal_B_nonzero"],
            "dressed_columns_certified_remainder_independent": f["certified_remainder_independent_nonzero"],
            "bare_columns_zero": f["contact_bare_zero"], "B_ratio_abs_range": f["B_ratio_abs_range"],
            "tail_bare_exact": f["tail_bare_exact"], "tail_ratio_ranges": f["tail_ratio_ranges"],
            "phi_q3": f["smearing_moments"]["q^3"],
            "c5_records_git_archive": f["c5_records"], "c5_adversary_cases": f["c5_adversary_cases"],
            "c5_adversary_evaluations": f["c5_adversary_evaluations"],
            "c5_critical_deviations": f["c5_critical_deviations"], "c5_crashes": f["c5_crashes"],
            "pytest_24m": f["pytest_24m"], "lean_24m_theorems": f["lean_24m"]["theorems"],
            "ledger_24m_core_seconds": f["ledger_24m_core_seconds"],
            "papers_verified": f["n_papers_verified"],
            "cpu_core_seconds_before_release": f["cpu_core_seconds_before_release"],
            "cpu_probe2_core_seconds": f["cpu_probe2_core_seconds"]},
        "input_sha256": {rel: sha(rel) for rel in HASHED},
    }


TEXT = {
    "F01": "N1 controls reproduce exactly (-1, (313/2500, 629/20000, 0, 0), crossed residues, 5/3), but 24M's circular zero-slice negative control returns True from a literal it supplies itself (pilot_checks.py lines 147-152); the audit's measured replacement (det C != 0, data-independent derived a3 bound) is flagged",
    "F02": "N=8 recovery reproduces on an 8-corner independent sample (8/8 inside pinned enclosures); full 320 not rerun",
    "F03": "C1 pure-GR source and all 9 bare new contacts vanish exactly (Phi[q^0..q^2] = 0); scope: bare columns only",
    "F04": "Data gap confirmed: no verified source gives the one-loop R^3-inserted single-minus finite part or rational terms; moot for the route (X01)",
    "F05": "Resolved negatively, no longer open: the profiled C1 a3 response is structurally absorbed by the dressed contacts (X01), so no measurement can make it useful",
    "F06": "C5 v2.2 replays 184 records per environment with 0 mismatches; 31 adversaries (61 evaluations), 0 critical deviations, 0 crashes",
    "F07": "Git-free replay: 21 byte-only benchmark qualifications identical, 21 commit-backed ones correctly lost without Git",
    "F08": "Confirmed open: no verified source gives a scheme-valid g0 inequality (finite-transfer analogue of BKZ (6.13)) or Standard Model coverage, and the audit derives neither",
    "F09": "Amended: verdict.py was also edited after the measurements (ecc82aa: all(values) -> 4 named keys); fail-closed, no verdict effect",
    "X01": "N2-data mischaracterizes the stop: all 9 dressed C1 contact columns are nonzero at O(lambda ln E), 6 certified remainder-independent, the same order as a3; the route is structurally obstructed for any remainder data",
    "X02": "N3 profiles only the 9 contacts of degree <= 8; degree-9 contacts enter C1 bare (y^3: -632736/18798828125, 0.62-23x the a3 response; x^3 y: 9.9-370x); the counting prose asks for an error bound beyond the truncation, but no gate text or verdict code implements one",
    "X03": "N2 inputs are hand-set booleans and the ordered gates stop at N2, so the data-independent structural N3 failure was never evaluated",
    "X04": "The post-measurement verdict.py edit is not disclosed in D14 (fail-closed: the old predicate passed N2 on an empty check set)",
    "X05": "C5 CLI accepts a duplicated JSON key (last value wins) and returns PASS[REPLAY-BENCHMARK] (adversary A14)",
    "X06": "C5 harness silently overwrites duplicate record ids: 16 items, 15 reported (adversary A31)",
    "X07": "Gluing finds a minimal-coupling x kappa_3 (a3) t13 residue <13>^2 [12]^2 [14]^2 [24]^2 in gamma+ gamma- h+ h+ (nonzero mod p at 3 seeds; analytic branch identity agrees), but 2510.12138 Table 2 lists no h+ h+ gamma+ gamma- entry; unresolved, first item of the G0 gate",
    "X08": "Hygiene: 24M pytest 80/0/0/0, Lean status reproduces byte-for-byte (12 theorems, 3/3 mutations), 4 reproduce modes pass read-only, figure Arial-only, ledger covers every output",
}


def findings_tsv(v):
    rows = ["id\tseverity\tfinding"] + [f"{k}\t{s}\t{TEXT[k]}" for k, s in v["grades"].items()]
    return "\n".join(rows) + "\n"


def main():
    f = facts()
    v = compute(f)
    c.write_json("results/verdict.json", {"facts": f, "verdict": v})
    (c.ROOT / "findings.tsv").write_text(findings_tsv(v))
    c.write_json("wave24_handoff.json", handoff(f, v))
    print(json.dumps({"route": v["route"]["grade"], "pilot": v["pilot"], "c5": v["c5"]["grade"],
                      "link1": v["link1"]["verdict"], "tally": v["tally"], "f04": v["f04_three_way"],
                      "two_strike": v["two_strike"]["recommendation"]}, indent=1))


if __name__ == "__main__":
    main()
