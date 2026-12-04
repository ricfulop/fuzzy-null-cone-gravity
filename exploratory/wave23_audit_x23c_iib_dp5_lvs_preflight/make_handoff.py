"""Build wave24_handoff.json from this audit's outputs (no hand-typed headline numbers).

Every numerical field below is read from outputs/*.json; verdict strings and the step order are
the audit's recommendations. tests/test_audit.py rebuilds this dict and fails on any difference,
and mutates every leaf to show the check is live.
"""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"

AUDITED_COMMIT = "9d647f0214d6e46dbe0d868229cd668ea4af1c53"
BASE_COMMIT = "35f67a9beda43ede9f3e26620517ffbb4a975e1b"
BRIEF_SHA256 = "1a1e3144883603227e9b9f236c6873f67ab1a462a34d458007906d3b21d9d48e"


def load(name):
    with open(OUT / (name + ".json")) as fh:
        return json.load(fh)


def r(x, nd=4):
    return float(round(x, nd))


def sig(x, n=3):
    return float("%.*e" % (n - 1, x))


def build():
    g, c, e, s, lv, rr, lean = (load(n) for n in ("geometry_audit", "charges_audit", "e3_ext_audit",
                                                  "solver_control", "lvs_checks", "rerun_23c",
                                                  "lean_validation"))
    bare = e["bare_E3_SO8"]
    odd = e["odd_flux_E3"]
    sp1 = e["sp1_rank2_E3"]
    mc = lv["model1_control"]
    t4 = mc["table4"]
    per_finding = {"F01": "VERIFIED_PASS", "F02": "VERIFIED_PASS", "F03": "VERIFIED_PASS",
                   "F04": "VERIFIED_PASS", "F05": "VERIFIED_PASS", "F06": "MAJOR",
                   "F07": "VERIFIED_PASS", "F08": "OPEN", "F09": "OPEN", "F10": "OPEN"}
    audit_findings = {"A01": "MAJOR", "A02": "MAJOR", "A03": "MAJOR", "A04": "MAJOR", "A05": "MINOR",
                      "A06": "MINOR", "A07": "MINOR", "A08": "MINOR", "A09": "OPEN", "A10": "OPEN"}
    tally = {k: sum(1 for v in list(per_finding.values()) + list(audit_findings.values()) if v == k)
             for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    return {
        "schema": 1,
        "audit": "X23C",
        "audited_track": "23C",
        "audited_commit": AUDITED_COMMIT,
        "base_commit": BASE_COMMIT,
        "brief_sha256": BRIEF_SHA256,
        "core_link": 3,
        "core_link_criterion": "C1",
        "recommendation": "HOLD",
        "tbrane_ds_endpoint_recommendation": "KILL_SCOPED_UNLESS_GATE_J_REBUTS_2609.35985",
        "verdicts": {
            "geometry_and_orientifold": "CONFIRMED",
            "e3_obstruction": "CONFIRMED_SCOPED_TO_UNFLUXED_E3",
            "solver_control": "NOT_REPRODUCED",
            "solver_cause": "SOURCE_INCONSISTENCY_AND_AMBIGUITY_NOT_23C_CONVENTION_ERROR",
            "route": "HOLD",
            "six_core_hour_e3_computation": "NO-GO",
        },
        "per_finding": per_finding,
        "audit_findings": audit_findings,
        "severity_tally": tally,
        "geometry": {
            "h11": g["h11"], "h21": g["h21"], "euler": g["euler"],
            "kappa_bbb_222_333_444": [g["intersections_J_basis"][k] for k in ("k_bbb", "k_222", "k_333", "k_444")],
            "c2_dot_J": g["c2_dot_J"],
            "D5_cubed": g["orientifold"]["D5_cubed"], "c2_dot_D5": g["orientifold"]["c2_dot_D5"],
            "chi_O7": g["orientifold"]["chi_O7"], "o3_count": g["orientifold"]["o3_count"],
            "h11_plus_minus": g["orientifold"]["h11_plus_minus"],
            "h21_plus_minus": g["orientifold"]["h21_plus_minus"],
            "dim_H3_minus": g["orientifold"]["dim_H3_minus"],
            "character_2_2_1_1_degree_on_D2_D3_D4": g["kahler"]["swiss_cheese"]["character_2_2_1_1_degree_on_D2_D3_D4"],
        },
        "tadpole": {
            "normalization": "covering",
            "hidden_covering": c["budget"]["hidden_covering"],
            "visible_covering": c["budget"]["visible_covering"],
            "flux_plus_mobile_D3_covering": c["budget"]["flux_plus_mobile_D3_covering"],
            "flux_plus_mobile_D3_quotient": c["budget"]["flux_plus_mobile_D3_quotient"],
            "sp1_flux_room_covering": [c["sp1_flux_room_covering"][k] for k in ("m=(1,0)", "m=(2,0)")],
            "freed_witten_integral": all(x["integral"] for x in c["freed_witten"]["D7_stack"])
            and c["freed_witten"]["E3_on_D3"]["integral"] and c["freed_witten"]["E3_on_D4"]["integral"],
        },
        "e3": {
            "unfluxed_ext_dims_D3": bare["D3"]["ext_dims_0_to_3"],
            "unfluxed_ext_dims_D4": bare["D4"]["ext_dims_0_to_3"],
            "map_independent": bare["D3"]["map_independent"] and bare["D4"]["map_independent"],
            "curve_bundle_trivializing_monomials": {k: [cb["monomial"] for cb in bare[k]["curve_bundles"]]
                                                    for k in ("D3", "D4")},
            "every_d7_deformation_is_a_tachyon_map": e["d7_deformations"]["complex_deformations"]["Ext1_GG_is_map_deformations_only"]
            and e["d7_deformations"]["no_H1_type_D7_D7_class"],
            "mass_matrix_rank_for_every_holomorphic_d7_vev": 0 if (
                bare["D3"]["map_independent"] and bare["D4"]["map_independent"]
                and e["d7_deformations"]["complex_deformations"]["Ext1_GG_is_map_deformations_only"]) else None,
            "tbrane_sections_h0_D5_O_Db_minus_D3_minus_D4": e["d7_deformations"]["classes"]["-(Db-D2)"]["h_D5_M_plus_D5"][0],
            "odd_flux_witness": {
                "n_roots_per_dp5": odd["n_roots"],
                "ext_dims_all_roots": [0, 0, 0, 0] if odd["all_roots_ext_zero"] else None,
                "root_lattice_gram_det": odd["root_lattice_gram_det"],
                "rigid_ext1_E_E": odd["rigid_ext1_E_E"],
                "extra_action_over_2pi": "1/g_s",
                "suppression_exp_minus_2pi_over_gs": {k: sig(v) for k, v in
                                                      lv["odd_flux_suppression_exp_minus_2pi_over_gs"].items()},
            },
            "sp1_rank2_omega_S": {
                "ext_dims_D3": sp1["D3"]["ext_dims_0_to_3"],
                "ext_dims_D4": sp1["D4"]["ext_dims_0_to_3"],
                "h0_T_S_1": sp1["D3"]["tangent"]["h0_T_S(1)"],
                "intersection_curve_genus": sp1["intersection_curve_genus"],
                "ext1_E_E_lower_bound": sp1["ext1_E_E_lower_bound"],
            },
        },
        "solver": {
            "verdict": s["verdict"],
            "flux_charge_Q": s["flux_charge_Q"],
            "baseline_max_abs_F": r(s["published_point"]["baseline_23C_frame"]["max_abs_F"], 2),
            "min_max_abs_F_over_variants": r(s["published_point"]["min_max_abs_F"], 2),
            "n_variants": s["published_point"]["n_variants"],
            "multistart_closest_g_s": r(s["classical_multistart"]["closest_physical_root"]["g_s"], 4),
            "gv_table_ratios_favour": s["gv"]["table_ratios_favour"],
            "n_source_issues": len(s["source_issues"]),
        },
        "lvs_control": {
            "dp6_tau_s": r(lv["dp6_lvs"]["tau_s"], 5),
            "junghans_V_s_bound_corrected": {k: sig(v) for k, v in mc["V_s_bound_corrected_uplift"].items()},
            "junghans_V_s_bound_source_normalization": {k: sig(v) for k, v in
                                                        mc["V_s_bound_source_uplift_normalization"].items()},
            "max_V_s_table4": r(mc["max_V_s_table4"], 3),
            "bare_E3_S_over_2pi_gs_0p1": {k: r(t4[k][0]["bare_E3_S_over_2pi"], 4) for k in ("chi_eff", "chi_full")},
            "log10_W0_over_A_needed_odd_flux_gs_0p1": {k: r(t4[k][0]["log10_W0_over_A_needed_odd_flux"], 3)
                                                       for k in ("chi_eff", "chi_full")},
        },
        "next": {
            "six_core_hour_computation": {
                "verdict": "NO-GO",
                "reason": "rank 0 for every holomorphic D7 VEV is forced (map-independent Ext, all D7 deformations are tachyon maps); replaced by the exact odd-flux witness already executed",
                "replacement_cpu_core_hours": 0.01,
            },
            "step_order": [
                "1 DONE: E3-D7 zero modes (unfluxed obstructed for all VEVs; 24 odd-root fluxed E3 per dP5 clean)",
                "2 Gate J (<=2 core-h, analytic): choose the C1 target; STOP the dS endpoint unless the 2609.35985 Sec. 3/6 bound is rebutted for Model I; for an AdS target show the T-brane brane moduli (2609.35985 Sec. 7) are stabilized",
                "3 Integral period pilot (<=8 core-h): integral symplectic frame for the 45 h21- moduli, validated on 1312.0014 Table 2 or a documented source correction",
                "4 PFV small-W0 search (<=32 core-h, own authorization): target |W0|/|A| scaled by exp(-2 pi/g_s)",
                "5 Sp(1) fallback last or dropped",
            ],
            "stop_rule": "STOP before step 3 if Gate J fails; STOP before step 4 if no integral period frame within 8 core-h; STOP step 4 if no perturbatively flat vacuum with covering N_flux <= 40 and g_s <= 0.3 is found within 32 core-h; never substitute a random [-2,2] flux enumeration for step 4",
            "budget_cap_core_hours": 42,
            "modal_candidate": False,
        },
        "a16": {"a_small_W0": "AGREE: enumeration cannot certify STOP; PFV required, target scaled by exp(-2 pi/g_s)",
                "b_e3_zero_modes": "SETTLED_EXACT_AT_HOLOMORPHIC_LEVEL",
                "c_sp1_branch": "WORSENS_E3_QUESTION",
                "d_two_loop_unification": "OPEN",
                "e_followup": "STOP_RULE_AND_ORDER_PROPOSED"},
        "a19_dark_radiation": "CONDITIONAL_LINK4_CHANNEL_REQUIRES_DERIVED_VISIBLE_COUPLINGS",
        "hygiene_23c": {
            "pytest_passed": rr["pytest_counts"].get("passed"),
            "handoff_fields": rr["handoff_field_paths"],
            "handoff_mutations_passed": rr["handoff_mutation_tests_passed"],
            "lean_rerun_identical": rr["lean_rerun_identical_to_committed"],
            "lean_theorems": len(rr["lean_rerun"]["theorems"]),
            "lean_mutations": len(rr["lean_rerun"]["mutations"]),
            "gv_file_equals_arxiv_raw": rr["gv_file_equals_arxiv_raw"],
            "gv_file_recommendation": "remove from repo; fetch with sha256 manifest (arXiv non-exclusive licence, no redistribution grant)",
        },
        "lean": {"theorems": len(lean["theorems"]), "warnings": lean["warnings"],
                 "sorry": lean["sorry_in_code"], "live_mutations": lean["live_mutations"],
                 "axioms_standard": lean["axioms_within_standard_set"]},
        "remote_spend_usd": 0,
        "push": False,
        "pull_request": False,
    }


def main():
    out = build()
    (HERE / "wave24_handoff.json").write_text(json.dumps(out, indent=1, sort_keys=True, allow_nan=False) + "\n")
    return out


if __name__ == "__main__":
    main()
    print("wrote wave24_handoff.json")
