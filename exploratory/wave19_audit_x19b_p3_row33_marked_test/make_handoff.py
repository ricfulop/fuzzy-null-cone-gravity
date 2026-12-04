"""Audit X19B: build audit_handoff.json from this folder's result files.

Every headline field is derived from a result JSON here (no free-standing
numbers), so test_audit.py can rebuild the handoff and compare it leaf by leaf.
The only transcribed numbers are CLAIMS_19B (from Track 19B's handoff.json and
science.json at commit 89ed22250c1cde7cbc779f22bea95f8b90be5031), used to
state agreement or disagreement.
"""
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDITED = "89ed22250c1cde7cbc779f22bea95f8b90be5031"
BASE = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"

# Transcribed from 19B handoff.json / science.json at 89ed222 (provenance above).
CLAIMS_19B = {
    "row33": {"chi": "864", "G_squared": "6", "N_D3": "33", "smith": [1, 1, 1, 1, 1, 3, 3, 3, 48, 144],
              "rank_L": 10, "x_order": 4, "x_square": "192", "c2_square": "768", "x_c2": "378",
              "six_family_order": 1, "six_family_N_D3": "24"},
    "point_fibre": {"G": "1/4", "c2": "-1", "x": "-1/4", "four_x": "-1", "residue": 3,
                    "det_dW3_dd6_dd7": 6051, "rational_chart_count": 8},
    "row43": {"U_square": "82/9", "Gprime_square": "84", "N_D3_prime": "2", "x_prime_dot_Z": "-1/4",
              "residue": 3, "Z_charts": 4},
    "controls": {"graph_x_1": "10", "graph_x_2": "1", "graph_t_1": "-3", "split_x_line": "3",
                 "split_x_residual": "60", "split_x_total": "63", "split_y_line": "4",
                 "split_y_residual": "80", "split_y_total": "84"},
    "pytest_tests": 10, "lean_theorems": 4, "lean_mutations": 3,
    "scope": {"44": "OBSTRUCTED", "39": "OBSTRUCTED", "43": "OBSTRUCTED", "38": "CONDITIONAL",
              "33": "OBSTRUCTED"},
}

# This audit's findings (ids are referenced from report.md; tests check the labels match).
FINDINGS = [
    ("A01", "VERIFIED_PASS", "F1", "Row-33 reference invariants, lattice and flux uniqueness"),
    ("A02", "VERIFIED_PASS", "F2", "Witness member smooth at 32003 and S = P1 x P1 contained, reduced, irreducible"),
    ("A03", "VERIFIED_PASS", "F2", "G.S = 1/4, c2.S = -1, x.S = -1/4 recomputed three ways"),
    ("A04", "VERIFIED_PASS", "F2", "Transport to the reference with stated hypotheses; non-flat fibre irrelevant"),
    ("A05", "VERIFIED_PASS", "F2", "Second witness V(e0,f1) on a new smooth member: x.S' = 1/4"),
    ("A06", "VERIFIED_PASS", "F5", "Row 43, a = 3: definition, N_D3' = 2 and x'.Z = -1/4"),
    ("A07", "VERIFIED_PASS", "F3/F4", "Integral controls agree at class level"),
    ("A08", "MINOR", "F6", "Row 38 is decidable: a smooth tuned member carries x.S = -1/8"),
    ("A09", "MINOR", "errata", "Positive-singlet residual differs from literal Table A.1 by k H^2 with k row-dependent"),
    ("A10", "VERIFIED_PASS", "hygiene", "19B clean replay, ancestry, mirror and JSON mutations"),
    ("A11", "OPEN", "F7", "Scope: other chambers, Hodge fluxes, lifts; mechanism generic across rows"),
]


def load(name):
    return json.loads((HERE / name).read_text())


def cert_summary(name):
    c = load(name)
    return {"prime": c["prime"], "charts_unit": c["charts_unit"], "charts_checked": c["charts_checked"],
            "all_maximal_cones": c["all_maximal_cones"], "cover_ok": c["cover_ok"],
            "smooth": c["cover_ok"] and c["charts_unit"] == c["charts_checked"] and c["charts_checked"] > 0,
            "member_file": c["member_file"]}


def charts_ok(recs):
    return bool(recs) and all(r["dimension"] == 2 and r["contained_in_Y"] and r["linear_generators"]
                              and r["prime_ideal"] for r in recs)


def residue4(four_x):
    return int(Fraction(four_x)) % 4


def build():
    r33 = load("row33_intersections.json")
    wg = load("witness_geometry.json")
    r43 = load("row43_candidate.json")
    r38 = load("row38_geometry.json")
    scope = load("scope_rows.json")
    ctl = load("controls33.json")
    lean = load("lean_check.json")
    rep = load("replay19b.json")
    full = load("replay19b_full.json")
    certs = {k: cert_summary(f"certs/{k}_smooth_p32003.json")
             for k in ("witness33", "second_witness33", "reference33", "row43_tuned", "row43_reference",
                       "row38_tuned")}

    pf = r33["point_fibre_surfaces"]
    w = r33["witness_surface"]
    s2 = pf["e0,f1"]
    row33 = {k: r33[k] for k in ("chi", "G_squared", "N_D3", "rank_L_gram", "rank_conditions",
                                 "rank_upper_bound_relations", "smith", "discriminant", "x_order_mod_L",
                                 "x_square", "c2_square", "x_c2", "six_family_order_mod_L",
                                 "six_family_N_D3", "published_residual_1p_equals_solved",
                                 "published_literal_1p_equals_solved",
                                 "onep_residual_minus_literal_equals_kH2_in_L",
                                 "solution_independent_of_2_1_reading", "all_cones_degree_one",
                                 "c1_restricts_to_zero")}
    witness = {
        "pair": w["pair"], "class": w["class"], "point": wg["witness_point"],
        "G": w["G"], "G_toric_restriction": pf["e1,f1"]["G_toric_restriction"],
        "G_published_representative": pf["e1,f1"]["G_published_groebner"],
        "c2": w["c2"], "c2_normal_bundle": pf["e1,f1"]["c2_normal_bundle"],
        "c2_toric_restriction": pf["e1,f1"]["c2_toric_restriction"],
        "x": w["x"], "four_x": w["four_x"], "marked_residue_mod4": w["marked_residue_mod4"],
        "S_dot_S": w["S_dot_S"], "euler_S": w["euler_S"], "wu_parity_ok": w["wu_parity_ok"],
        "star_cycle": pf["e1,f1"]["star_cycle"],
        "values_at_point": wg["witness_values_at_point"],
        "reference_values_at_point": wg["reference_values_at_point"],
        "det_dW3_dd6_dd7": wg["det_dW3_dd6_dd7_chart"],
        "same_W2_W3_as_reference": wg["same_W2_W3_as_reference"],
        "d8_witness": wg["d8_witness"], "d8_reference": wg["d8_reference"],
        "surface_charts": len(wg["witness_surface_charts"]),
        "surface_charts_linear_prime_contained": charts_ok(wg["witness_surface_charts"]),
        "reference_contains_surface": wg["reference_contains_witness_surface"],
        "smoothness": certs["witness33"],
    }
    sw = wg["second_witness"]
    second = {
        "pair": sw["pair"], "point": sw["point"], "needed_d": sw["needed"],
        "values_at_point": sw["values_at_point"], "same_W2_W3": sw["same_W2_W3"],
        "G": s2["G_groebner"], "c2": s2["c2_groebner"], "c2_normal_bundle": s2["c2_normal_bundle"],
        "x": s2["x"], "four_x": s2["four_x"], "marked_residue_mod4": residue4(s2["four_x"]),
        "surface_charts": len(sw["surface_charts"]),
        "surface_charts_linear_prime_contained": charts_ok(sw["surface_charts"]),
        "smoothness": certs["second_witness33"],
    }
    other33 = {k: {"needed_d": v["needed_d"], "x": v["x"], "realizable_with_d8_nonzero":
                   v["realizable_with_d8_nonzero"], "published_equals_solved_on_surface":
                   v["published_equals_solved_on_surface"]}
               for k, v in pf.items() if v.get("cone")}
    Z = r43["Z"]
    row43 = {
        "N_D3": r43["N_D3"], "G_squared": r43["G_squared"], "rank_L_gram": r43["rank_L_gram"],
        "rank_upper_bound_relations": r43["rank_upper_bound_relations"], "smith": r43["smith"],
        "x_order_mod_L": r43["x_order_mod_L"],
        "corrected_vector_equals_solved": r43["corrected_vector_equals_solved"],
        "printed_vector_equals_solved": r43["printed_vector_equals_solved"],
        "S43": r43["S43"], "U_square": r43["U_square"], "Gprime_square": r43["Gprime_square"],
        "N_D3_prime": r43["N_D3_prime"], "x_prime_dot_S": r43["x_prime_dot_S"],
        "G_prime_dot_S": r43["G_prime_dot_S"], "T_H_square": r43["T_H_square"],
        "Z_G": Z["G_groebner"], "Z_c2": Z["c2_groebner"], "Z_c2_normal_bundle": Z["c2_normal_bundle"],
        "Z_piS": Z["piS_groebner"], "Z_E1H": Z["E1H_groebner"], "x_prime_dot_Z": Z["x_prime"],
        "four_x_prime_dot_Z": Z["four_x_prime"], "marked_residue_mod4": Z["marked_residue_mod4"],
        "vertical_part_order_mod_L": r43["vertical_part_order_mod_L"],
        "p_prime_off_line": r43["p_prime_off_line"], "same_line": r43["same_line"],
        "tuned_values_at_p_prime": r43["tuned_values_at_p_prime"],
        "tuned_line_conditions": r43["tuned_line_conditions"],
        "reference_line_conditions": r43["reference_line_conditions"],
        "Z_charts": len(r43["Z_charts"]), "Z_charts_linear_prime_contained": charts_ok(r43["Z_charts"]),
        "S43_charts_in_tuned": len(r43["S43_charts_in_tuned"]),
        "S43_contained_in_tuned": bool(r43["S43_charts_in_tuned"]) and all(
            r["contained_in_Y"] for r in r43["S43_charts_in_tuned"]),
        "smoothness_tuned": certs["row43_tuned"], "smoothness_reference": certs["row43_reference"],
    }
    row38 = {"x": r38["x"], "G": r38["mark"]["G"], "c2": r38["mark"]["c2"], "S_dot_S": r38["mark"]["S_dot_S"],
             "eight_x": str(8 * Fraction(r38["x"])), "values_at_point": r38["values_at_point"],
             "surface_charts": len(r38["surface_charts"]),
             "surface_charts_linear_prime_contained": charts_ok(r38["surface_charts"]),
             "smoothness": certs["row38_tuned"]}
    row38_decided = row38["smoothness"]["smooth"] and row38["surface_charts_linear_prime_contained"] \
        and Fraction(row38["x"]).denominator != 1
    scope_out = {}
    for key, s in scope.items():
        nonint = sorted(k for k, v in s["point_fibre_surfaces"].items()
                        if v.get("x") is not None and not v["x_integral"] and not v["needs_constant_d8"])
        scope_out[key] = {"N_D3": s["N_D3"], "rank_L_gram": s["rank_L_gram"],
                          "rank_upper_bound_relations": s["rank_upper_bound_relations"],
                          "table_vector_equals_solved": s["table_vector_equals_solved"],
                          "table_vector_equals_solved_with_literal_1p":
                              s["table_vector_equals_solved_with_literal_1p"],
                          "onep_residual_minus_literal_equals_kH2_in_L":
                              s["onep_residual_minus_literal_equals_kH2_in_L"],
                          "x_e1_f1": s["point_fibre_surfaces"]["e1,f1"]["x"],
                          "nonintegral_realizable_point_surfaces": nonint}
    controls = {k: v["x"] for k, v in ctl["class_marks"].items()}
    controls_agree = all(controls[k] == v for k, v in CLAIMS_19B["controls"].items())
    sb = ctl["split_base_reference"]

    agree33 = (r33["chi"] == CLAIMS_19B["row33"]["chi"] and r33["G_squared"] == CLAIMS_19B["row33"]["G_squared"]
               and r33["N_D3"] == CLAIMS_19B["row33"]["N_D3"] and r33["smith"] == CLAIMS_19B["row33"]["smith"]
               and r33["rank_L_gram"] == CLAIMS_19B["row33"]["rank_L"]
               and r33["x_order_mod_L"] == CLAIMS_19B["row33"]["x_order"]
               and r33["x_square"] == CLAIMS_19B["row33"]["x_square"]
               and r33["c2_square"] == CLAIMS_19B["row33"]["c2_square"]
               and r33["x_c2"] == CLAIMS_19B["row33"]["x_c2"]
               and r33["six_family_order_mod_L"] == CLAIMS_19B["row33"]["six_family_order"]
               and r33["six_family_N_D3"] == CLAIMS_19B["row33"]["six_family_N_D3"])
    agree_pf = (witness["G"] == CLAIMS_19B["point_fibre"]["G"] and witness["c2"] == CLAIMS_19B["point_fibre"]["c2"]
                and witness["x"] == CLAIMS_19B["point_fibre"]["x"]
                and witness["marked_residue_mod4"] == CLAIMS_19B["point_fibre"]["residue"]
                and witness["det_dW3_dd6_dd7"] == CLAIMS_19B["point_fibre"]["det_dW3_dd6_dd7"]
                and witness["surface_charts"] == CLAIMS_19B["point_fibre"]["rational_chart_count"])
    agree43 = (row43["U_square"] == CLAIMS_19B["row43"]["U_square"]
               and row43["Gprime_square"] == CLAIMS_19B["row43"]["Gprime_square"]
               and row43["N_D3_prime"] == CLAIMS_19B["row43"]["N_D3_prime"]
               and row43["x_prime_dot_Z"] == CLAIMS_19B["row43"]["x_prime_dot_Z"]
               and row43["marked_residue_mod4"] == CLAIMS_19B["row43"]["residue"]
               and row43["Z_charts"] == CLAIMS_19B["row43"]["Z_charts"])
    transport_ok = (witness["smoothness"]["smooth"] and certs["reference33"]["smooth"]
                    and witness["same_W2_W3_as_reference"] and row33["published_residual_1p_equals_solved"]
                    and row33["rank_L_gram"] == row33["rank_upper_bound_relations"])
    row33_obstructed = (agree_pf and transport_ok and witness["surface_charts_linear_prime_contained"]
                        and Fraction(witness["x"]).denominator != 1
                        and witness["G"] == witness["G_toric_restriction"] == witness["G_published_representative"]
                        and witness["c2"] == witness["c2_normal_bundle"] == witness["c2_toric_restriction"])
    second_ok = (second["smoothness"]["smooth"] and second["surface_charts_linear_prime_contained"]
                 and Fraction(second["x"]).denominator != 1)
    row43_obstructed = (agree43 and row43["smoothness_tuned"]["smooth"] and row43["Z_charts_linear_prime_contained"]
                        and row43["same_line"] and row43["S43_contained_in_tuned"])
    replay = {
        "head": rep["head"], "status_clean": rep["status_clean"], "base_is_ancestor": rep["base_is_ancestor"],
        "quarantine_not_ancestor": rep["quarantine_not_ancestor"], "file_count": rep["file_count"],
        "mirror_byte_identical": rep["mirror_byte_identical"],
        "control_character_files": rep["control_character_files"],
        "banned_token_files": rep["banned_token_files"],
        "banned_token_in_commit_message": rep["banned_token_in_commit_message"],
        "pytest": {k: rep["pytest"][k] for k in ("passed", "failed", "skipped", "warnings", "errors")},
        "pytest_test_count": len(rep["pytest"]["test_ids"]),
        "lean_19b": {k: rep["lean"].get(k) for k in sorted(rep["lean"]) if k != "seconds"},
        "reproduce_light_returncode": rep["reproduce_light"]["returncode"],
        "reproduce_light_changed_files": rep["reproduce_light_changed_files"],
        "reproduce_full_returncode": full["reproduce_full"]["returncode"],
        "reproduce_full_changed_files": full["reproduce_full_changed_files"],
        "reproduce_full_seconds": full["reproduce_full"]["seconds"],
        "mutations": [{"file": m["file"], "path": m["path"], "caught": m["caught"],
                       "failed_tests": m["failed_tests"]} for m in rep["mutations"]],
        "all_mutations_caught": rep["all_mutations_caught"],
        "full_run_mutations_caught": full["all_mutations_caught"],
        "clone_clean_after": rep["clone_clean_after"] == [] and full["clone_clean_after"] == [],
    }
    tally = {lab: sum(1 for f in FINDINGS if f[1] == lab)
             for lab in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    claims = {"F1": "VERIFIED_PASS", "F2": "VERIFIED_PASS" if row33_obstructed else "OPEN",
              "F3": "VERIFIED_PASS" if controls_agree else "OPEN",
              "F4": "VERIFIED_PASS" if controls_agree else "OPEN",
              "F5": "VERIFIED_PASS" if row43_obstructed else "OPEN",
              "F6": "MINOR" if row38_decided else "VERIFIED_PASS", "F7": "OPEN"}
    verdicts = {
        "row33": "OBSTRUCTED CONFIRMED" if row33_obstructed and second_ok else "OPEN",
        "row43_a3": "OBSTRUCTED CONFIRMED" if row43_obstructed else "OPEN",
        "row38": "OBSTRUCTED (decided by this audit)" if row38_decided else "CONDITIONAL",
        "p3_backup_recommendation": "KILL within audited scope",
        "add_point_fibre_screen_to_19A": True,
    }
    return {
        "audit": "X19B", "audited_commit": AUDITED, "base_commit": BASE,
        "verdicts": verdicts, "claims_19B": claims, "severity_tally": tally,
        "findings": [{"id": i, "label": lab, "claim": c, "title": t} for i, lab, c, t in FINDINGS],
        "agreement_with_19B": {"row33": agree33, "point_fibre": agree_pf, "row43": agree43,
                               "controls": controls_agree},
        "row33": row33, "witness": witness, "second_witness": second, "row33_other_point_surfaces": other33,
        "reference33_smoothness": certs["reference33"], "transport_hypotheses_met": transport_ok,
        "row43_a3": row43, "row38": row38, "scope": scope_out,
        "controls_class_marks": controls,
        "split_base_reference": sb,
        "lean": {"theorem_count": lean["theorem_count"], "compiles": lean["compiles"],
                 "warnings": lean["warnings"], "sorry": lean["sorry"], "native_decide": lean["native_decide"],
                 "axioms_used": lean["axioms_used"], "axioms_allowed": lean["axioms_allowed"],
                 "mutations_rejected": lean["mutations_rejected"], "mutation_count": len(lean["mutations"])},
        "replay_19B": replay,
        "remote_spend_usd": 0, "pushed": False, "pull_request": False,
    }


def main():
    out = build()
    (HERE / "audit_handoff.json").write_text(json.dumps(out, indent=1, ensure_ascii=False,
                                                        allow_nan=False) + "\n")
    print(json.dumps({k: out[k] for k in ("verdicts", "claims_19B", "severity_tally", "agreement_with_19B")},
                     indent=1))


if __name__ == "__main__":
    main()
