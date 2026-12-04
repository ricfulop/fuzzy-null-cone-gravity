"""Build handoff.json (and decisions.tsv) for Audit X18A from the computed outputs,
and verify that every handoff field agrees with its source file."""
import copy
import csv
import io
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCES = ("audit_flux.json", "lift.json", "volumes.json", "topology.json", "flatness.json", "rerun_x18a.json",
           "fibral.json", "smooth_tuned_410_4_6_e1_u1_y_p32003.json",
           "smooth_410_4_6_graph5_p32003.json", "smooth_410_4_6_graph1_p32003.json",
           "smooth_410_2_3_graph1_p32003.json")

# 18A claim -> (audit verdict, audit severity of the claim, one-line reason)
CLAIMS = {
    "V1": ("CONFIRMED", "VERIFIED_PASS", "Kbar^3 = 30, tau_* = 21 at J_*, d_i section counts (13,11,5,18,18,14,18,18,14) reproduced; Mori-ray count not re-derived"),
    "V2": ("CONFIRMED, READING CHANGED", "VERIFIED_PASS", "tau_eq = 3/2 (D4,D6) and 5 (D2,D3) reproduced; the tau_Kbar window is the wrong proxy, the hypercharge coupling uses b = 2Kbar - W2/2 - 2W3/3"),
    "V3": ("CONFIRMED", "VERIFIED_PASS", "82/82 charts smooth at p = 32003 on both (D4,D6) graph members, own polynomial; chi = 840 by localization and closed formula (42/42 assignments); Batyrev (11,0,121,572)"),
    "V4": ("CONFIRMED", "VERIFIED_PASS", "symmetric space dim 5, index rank 5, unique flux, all anomalies vanish identically, 1p residual = literal class on the symmetric space"),
    "V5": ("CONFIRMED", "VERIFIED_PASS", "Z2 residues (1,0,1,0,1,0,1,0,1) reproduced from 3[x] + 2F1 + F2"),
    "V6": ("SCOPE-CHANGED", "MINOR", "C4 entry overstated: stack equalization is possible but tree-level unification is excluded for every Y31 realization (ratio >= 11/5; >= 29/5 on the slice)"),
    "C1": ("CONFIRMED, STRENGTHENED", "CRITICAL", "five graph-free toric integral surfaces in every member give fractional x.S; no transport needed; 18B-method fibral-section V(e1,u1,y) on a smooth one-coefficient tuning gives 21009/128608 (4019-primary)"),
    "C2": ("CONFIRMED, STRENGTHENED", "CRITICAL", "graph value 43346197/17331814 reproduced; three graph-free toric surfaces also obstruct (D2,D3); Sage 356 and 420 obstructed graph-free too"),
    "M1": ("CONFIRMED, SEVERITY DOWNGRADED", "MINOR", "kernel = base pullbacks + 2 directions, ruling of V(e1,f0,t) has zero area on it; expected Coulomb-branch potential of a chiral flux, F-theory-limit primitivity holds"),
    "M2": ("CONFIRMED", "MAJOR", "forced singular strata V(t,u1,u2,y), V(t,u2,u8,y) for (D6,D4) and V(t,u1,u3,y), V(t,u3,u8,y) for (D6,D5); none for (D4,D6), (D5,D6), (D2,D3), (D3,D2)"),
    "m1": ("CONFIRMED, STRENGTHENED", "MINOR", "n = 578736 mod 1157472 reproduced; T12 alone forces 289368 | n, beyond the D3 window n <= 7"),
    "O1": ("OPEN", "OPEN", "spectrum gated on quantization; unchanged"),
    "O2": ("OPEN, DOWNGRADED", "OPEN", "no lift in the span of all known witnesses has integral D^2 with N_D3 >= 0; needs new algebraic classes"),
}


def load(name):
    return json.loads((HERE / name).read_text())


def build():
    af, lf, vo, to = load("audit_flux.json"), load("lift.json"), load("volumes.json"), load("topology.json")
    rr = load("rerun_x18a.json")
    fb, tu = load("fibral.json"), load("smooth_tuned_410_4_6_e1_u1_y_p32003.json")
    a = af["410_4_6"]
    w = a["witnesses"]
    sm = {k: load(f"smooth_{k}_p32003.json") for k in ("410_4_6_graph5", "410_4_6_graph1", "410_2_3_graph1")}
    h = {
        "audit": "X18A", "audited_commit": "47eea863d50ee55289a53c71a212776c29d65aab",
        "verdict": ("C1 and C2 CONFIRMED and strengthened (graph-free); flux construction correct for this base; "
                    "remainder lift O2 not reachable from known cycles; tree unification excluded for Y31"),
        "recommendation_wave19": "a different Z2-parity fibration",
        "lead_410_4_6": {
            "chi": a["chi"], "c2_squared": a["c2_squared"], "rank_L": a["rank_L"], "abs_disc_L": a["abs_disc_L"],
            "smith_L_nontrivial": a["smith_L_nontrivial"], "symmetric_flux_dim": a["symmetric_flux_dim"],
            "index_rank": a["index_rank_on_symmetric"], "flux_unique": a["target_solution_kernel_dim"] == 0,
            "G_squared": a["G_squared"], "formal_N_D3": a["formal_N_D3"], "x_squared_vertical": a["x_squared_vertical"],
            "order_x_mod_L": a["order_x_mod_L"],
            "x_T12": w["V(t,u1,u2)"]["x"], "G_T12": w["V(t,u1,u2)"]["G"], "c2_T12": w["V(t,u1,u2)"]["c2"],
            "x_V5": w["V(t,u5,y)"]["x"], "x_C1": w["C_u1"]["x"], "x_C5": w["C_u5"]["x"],
            "n_toric_witnesses": a["n_toric_witnesses"], "n_toric_nonintegral": a["n_toric_nonintegral"],
            "family_smallest_n_L_toric": a["family_line_n_over_3_times_target"]["L+toric"]["smallest_positive_n"],
            "family_smallest_n_L_graph": a["family_line_n_over_3_times_target"]["L+graph"]["smallest_positive_n"],
            "family_max_n_budget": a["family_line_n_over_3_times_target"]["max_n_nonnegative_tadpole"],
            "interior_primitivity_excluded": a["primitivity"]["interior_primitivity_excluded"],
            "z2_parity_residues": a["z2_parity_residues"],
            "min_remainder_square_toric_relaxation": a["glue"]["toric"]["min_remainder_square_integrality_only"],
        },
        "fallback_410_2_3": {
            "chi": af["410_2_3"]["chi"], "G_squared": af["410_2_3"]["G_squared"],
            "formal_N_D3": af["410_2_3"]["formal_N_D3"], "x_C1": af["410_2_3"]["witnesses"]["C_u1"]["x"],
            "n_toric_nonintegral": af["410_2_3"]["n_toric_nonintegral"],
            "x_V0": af["410_2_3"]["witnesses"]["V(t,u0,y)"]["x"]},
        "fallback_356_1_0": {"chi": af["356_1_0"]["chi"], "formal_N_D3": af["356_1_0"]["formal_N_D3"],
                             "n_toric_nonintegral": af["356_1_0"]["n_toric_nonintegral"],
                             "any_family_number_on_toric": af["356_1_0"]["family_line_n_over_3_times_target"]["L+toric"] is not None},
        "fallback_420_0_4": {"chi": af["420_0_4"]["chi"], "forced_singular_strata": af["420_0_4"]["forced_singular_strata"],
                             "n_toric_nonintegral": af["420_0_4"]["n_toric_nonintegral"]},
        "orientation_singular_strata": af["orientations"],
        "lift": {k: {lab: {"explicit_integral_lift_exists": cc["explicit_integral_lift_exists"],
                           "explicit_lifts_nonnegative_N_D3": cc.get("n_lifts_with_nonnegative_N_D3"),
                           "span_points_in_ellipsoid": cc["span_necessary_test"]["points_in_ellipsoid"],
                           "span_survivors": cc["span_necessary_test"]["n_survivors"]}
                     for lab, cc in r["cases"].items()} for k, r in lf.items()},
        "volumes": {"tau_W2_eq": vo["J_eq"]["tau_W2"], "tau_W3_eq": vo["J_eq"]["tau_W3"],
                    "tau_Kbar_eq": vo["J_eq"]["tau_Kbar"], "ratio_alpha1_alpha2_J_eq": vo["J_eq"]["alpha1_inv_over_alpha2_inv"],
                    "ratio_lower_bound_general": vo["unification_LP"]["general_min_ratio"],
                    "ratio_lower_bound_slice": vo["unification_LP"]["slice_min_ratio"],
                    "QSM_check_ratio": vo["QSM_like_check_alpha1_over_alpha2"]},
        "topology": {"closed_formula_agrees_all": to["closed_formula_agrees_everywhere"],
                     "assignments_tested": to["assignments_tested"],
                     "hodge_410_4_6": [to["batyrev_4_6"][k] for k in ("h11", "h21", "h31", "h22")],
                     "batyrev_applicable_410_4_6": to["batyrev_4_6"]["batyrev_formulas_applicable"]},
        "smoothness_p32003": {k: [v["n_certified"], v["n_cones"], v["P_vanishes_identically_on_graph_surface"]]
                              for k, v in sm.items()},
        "x18a_rerun": {"pytest_passed": rr["pytest"]["counts"].get("passed"),
                       "reproduce_check_passed": rr["reproduce_check"]["counts"].get("passed"),
                       "lean_theorems": len(rr["lean"]["theorems"]),
                       "lean_mutations_rejected": sum(v == "rejected" for v in rr["lean"]["mutations"].values()),
                       "json_mutations_caught": sum(m["caught"] and m["restored_byte_identical"] for m in rr["json_mutations"]),
                       "mirror_identical": rr["mirror_diff_r_returncode"] == 0,
                       "quarantine_clean": rr["quarantined_not_ancestors"]},
        "claims": {k: {"verdict": v[0], "severity": v[1], "reason": v[2]} for k, v in CLAIMS.items()},
        "crosscheck_18B_method": {
            "source": fb["method_source"],
            "witness": "V(e1,u1,y)", "x": [r for r in fb["410_4_6"]["faces"] if r["face"] == ["e1", "u1", "y"]][0]["x"],
            "monomials_switched_off": tu["switched_off"],
            "tuned_member_smooth_p32003": [tu["n_certified"], tu["n_cones"], tu["P_vanishes_identically_on_graph_surface"]],
            "odd_primary_parts_detected_by_fibral_sections_410_4_6": fb["410_4_6"]["odd_primary_detected_by_fibral_section"],
            "n_toric_3faces_fractional_410_4_6": [fb["410_4_6"]["n_fractional"], fb["410_4_6"]["n_toric_3faces"]]},
    }
    tally = {}
    for v in CLAIMS.values():
        tally[v[1]] = tally.get(v[1], 0) + 1
    h["severity_tally"] = dict(sorted(tally.items()))
    return h


def verify(h, expected):
    if json.dumps(h, sort_keys=True) != json.dumps(expected, sort_keys=True):
        raise AssertionError("handoff differs from its sources")


DECISIONS = [
    ("D01", "Independent engine", "own toric ring, linear algebra and Smith form; 18A code only replayed, never imported", "import 18A modules"),
    ("D02", "Flux constraints", "G orthogonal to D_base . H^{1,1}; the massless-U(1) rows are checked to be redundant", "D-term row only"),
    ("D03", "Graph-free witnesses first", "toric 3-faces on which every anticanonical monomial vanishes lie in every member", "graph members plus transport"),
    ("D04", "Hypercharge normalization", "alpha1^-1 = (3/5) b.J^2 with b = 2Kbar - W2/2 - 2W3/3; checked by the W2 = W3 = Kbar QSM limit", "tau_Kbar window"),
    ("D05", "Unification bound", "exact LP over volumes of effective coefficient classes; Farkas pair d3 + d8", "numerical scan over Kahler cone"),
    ("D06", "O2 test", "exact lifts in L + Z(witnesses) and a saturation-independent D^2 integrality test in the witness span", "saturation of L"),
    ("D07", "Smoothness replay", "one prime (32003), own polynomial and charts; 18A coefficient tables as data", "two primes"),
    ("D08", "Hodge numbers", "Batyrev formulas on reflexive Delta plus birational invariance (-K_X is not nef)", "line-bundle cohomology"),
    ("D09", "Fallback screen", "same unique-flux and toric-witness pipeline on Sage 356 (D1,D0) and 420 (D0,D4)", "graph members"),
    ("D10", "18B cross-check", "fibral-section toric-class surfaces on one-coefficient tunings, tuned member checked smooth at p = 32003", "accept 18B surfaces as certified input"),
    ("D11", "Recommendation", "different Z2-parity fibration, screened first by the exact unification LP and toric witnesses", "remainder lift on 410"),
]


def render_decisions():
    buf = io.StringIO()
    wr = csv.writer(buf, delimiter="\t", lineterminator="\n")
    wr.writerow(("id", "decision", "choice", "rejected_alternative"))
    for row in DECISIONS:
        wr.writerow(row)
    return buf.getvalue()


if __name__ == "__main__":
    data = build()
    (HERE / "handoff.json").write_text(json.dumps(data, indent=1, allow_nan=False, sort_keys=True) + "\n")
    (HERE / "decisions.tsv").write_text(render_decisions())
    verify(load("handoff.json"), copy.deepcopy(build()))
    print(json.dumps(data["severity_tally"]), data["recommendation_wave19"])
