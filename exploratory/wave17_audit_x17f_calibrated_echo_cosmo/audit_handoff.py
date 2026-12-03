"""Build the compact handoff from the frozen and independently replayed evidence."""
import json

from audit_io import HERE, TIP, load, save

LABELS = {
    "Union3": "C4-only marginal preference on frozen supplement; familywise preference undetermined",
    "DES-SN5YR": "undetermined",
    "Pantheon+": "frozen rule says falsified; supplement gives undetermined",
}


def read(name):
    return json.loads((HERE/name).read_text())


def build():
    echo = read("echo_audit.json")
    sim = read("cosmo_sim_audit.json")
    exact = read("c4_fit_audit.json")
    profile = read("c4_profile_audit.json")
    source = read("source_audit.json")
    cal = load("cosmo_calibration_results.json")
    track_handoff = load("track17f_handoff.json")
    events = {}
    for event in ("GW150914","GW190519_153544"):
        a = echo[event]["analyses"]["primary"]
        secondary = echo[event]["analyses"]["secondary"]
        events[event] = {
            "verdict": "NULL_CONFIRMED" if event=="GW150914" else "NULL_RANK_CONFIRMED_SENSITIVITY_HOLD",
            "N": a["N"], "P": a["P"], "P95":a["P95"],
            "primary_exactly_one_row_floor": a["actual_min_if_exactly_one_row_wins"],
            "secondary_exactly_one_row_floor": secondary["actual_min_if_exactly_one_row_wins"],
            "N_above_25_removed":a["N"]-secondary["N"],
        }
    cosmology = {}
    for sample,outcome in LABELS.items():
        j = sim["families"][sample]
        decisions = track_handoff["cosmology_registered_decisions"][sample]
        cosmology[sample] = {
            "verdict":outcome,
            "caveat":"A_L is free and profiled. C4 uses smoothing-only A_L. This is not a detection.",
            "registered_C4_p":cal[f"C4|{sample}"]["sup_p"]["p"],
            "registered_C4_p95":cal[f"C4|{sample}"]["sup_p"]["p95"],
            "supplement_C4_p":j["marginal_minimum_200k"],
            "registered_outcome":decisions["decision"],
            "supplement_outcome":decisions["decision_supplement_200k"],
            "conditional_joint_corner_p_ranges":[min(v["p"] for v in j["scenarios"].values()),
                                                 max(v["p"] for v in j["scenarios"].values())],
            "conditional_joint_corner_p_scenarios":{k:v["p"] for k,v in j["scenarios"].items()},
            "dependence_free_bounds_at_marginal_point_estimates":j["bounds_at_point_estimates"],
        }
    return {
        "schema":"wave17_cross_family_audit_x17f",
        "audited_tip": TIP,
        "label":"phenomenological",
        "preregistration":"Frozen committed rule retained. Secondary veto background-adaptive before echo statistic. D32-D37 p-input and sensitivity reporting post-fit.",
        "echo":events,
        "two_event_sidak":echo["combined_sidak"],
        "replayed_injections_GW150914":{k:v["alpha_50"] for k,v in echo["GW150914"]["injections"].items()},
        "cosmology":cosmology,
        "independent_C4_Union3_Q":exact["Q"],
        "independent_C4_Union3_lambda_corner":sim["C4_Union3_corner_bootstrap"]["p_at_independent_Q"],
        "C4_Union3_observed_fixed_coordinate_delta_Q":profile["observed_at_exact_fit_coordinates_delta_Q"],
        "C4_Union3_tail_full_minus_grid_Q":profile["tail_draw"]["full_minus_grid_Q"],
        "profiled_A_L_range_CPL_and_nonphantom":source["A_L_CPL_and_nonphantom_actual_range"],
        "gate_5":"OPEN_PHENOMENOLOGICAL_ONLY",
        "BAO_DR3":track_handoff["bao_z0p934"],
        "recommended_next_computation":"Pre-register a same-kernel DESI DR3 test using an independent increment or a DR2-conditional prediction.",
    }


if __name__=="__main__":
    save("wave18_19_handoff.json",build())
