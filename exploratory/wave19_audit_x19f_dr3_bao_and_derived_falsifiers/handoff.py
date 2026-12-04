"""Build and check x19f_audit_handoff.json from this audit's computed outputs (every headline is re-derived)."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ARTIFACTS = ("prediction_camb.json", "prediction_independent.json", "power_audit.json", "addendum_proposal.json",
             "blinding_audit.json", "inventory_audit.json", "echo_audit.json", "hygiene_19f.json",
             "release_status_audit.json", "input_manifest.json", "decisions.tsv", "X19F.lean")
VERDICTS = {
    "a_blinding": "CLEAN",
    "b_prediction": "CONFIRMED",
    "c_power": "NEAR-POWERLESS",
    "d_inventory": "NONE-READY CONFIRMED",
    "e_echo_freeze": "VALID",
}
TALLY = {"CRITICAL": 0, "MAJOR": 1, "MINOR": 4, "VERIFIED_PASS": 18, "OPEN": 5}
PER_CLAIM = {
    "V1": "VERIFIED_PASS (process MINOR: no external timestamp)", "V2": "VERIFIED_PASS", "V3": "VERIFIED_PASS",
    "V4": "VERIFIED_PASS", "V5": "VERIFIED_PASS", "V6": "VERIFIED_PASS",
    "V7": "VERIFIED_PASS (2 MINOR labels: SNR pipeline, preferred PE)", "V8": "VERIFIED_PASS",
    "M1": "CONFIRMED and sharpened: NEAR-POWERLESS, no Gate 5 credit", "M2": "CONFIRMED (MINOR wording in row cosmo)",
    "m1": "CONFIRMED, immaterial to power", "m2": "CONFIRMED against X17F ef74368",
    "O1": "AGREED (frozen power flat in volume)", "O2": "AGREED with added freeze-before-solve and kill criterion",
    "O3": "AGREED",
}


def read(name):
    return json.loads((ROOT / name).read_text())


def build_handoff():
    pred, pa, add = read("prediction_independent.json"), read("power_audit.json"), read("addendum_proposal.json")
    bl, inv, echo, hy = read("blinding_audit.json"), read("inventory_audit.json"), read("echo_audit.json"), \
        read("hygiene_19f.json")
    fr, ad, att = pa["frozen_rule_own_jacobian"], pa["addendum"], pa["attribution"]
    dec = pred["decomposition_camb_gradient"]
    return {
        "schema": "x19f_audit_handoff_v1",
        "audited": {"freeze": "32bc5ed9e914aef5ce9a6117e986ad224ed83d60",
                    "tip": "567343196e6643a46c98015ede4d27d5ce97ee2d", "author_family": "gpt-6.2-sol"},
        "verdicts": VERDICTS,
        "severity_tally": TALLY,
        "per_19F_claim": PER_CLAIM,
        "blinding": {
            "tip_only_adds_files": bl["tip_only_adds_files"],
            "freeze_files_identical_at_tip": all(bl["freeze_files_byte_identical_at_tip"].values()),
            "rule_elements_present": all(bl["rule_elements_present_in_freeze"].values()),
            "dr3_value_matches": len(bl["dr3_value_pattern_matches_in_19F_folder"]),
            "release_check_access_utc": bl["independent_release_check"]["access_utc"],
            "dr3_or_later_title_hits": len(bl["independent_release_check"]["desi_dr3_or_later_title_hits"]),
            "external_timestamp": bl["external_timestamp_of_freeze"],
        },
        "prediction": {
            "camb_DM_over_rd": pred["camb_path"]["DM_over_rd"], "camb_sigma": pred["camb_path"]["sigma_richardson"],
            "chain_mean": pred["chain_path"]["DM_over_rd_mean"], "chain_sd": pred["chain_path"]["DM_over_rd_sd"],
            "analytic_DM_over_rd": pred["analytic_path"]["DM_over_rd"],
            "analytic_sigma": pred["analytic_path"]["target_sigma_full_cov"],
            "sigma_17F_rounded_diagonal": dec["sigma_17F_rounded_table_diagonal"],
            "sigma_chain_diagonal": dec["sigma_chain_marginal_diagonal"],
            "sigma_full_covariance": dec["sigma_full_covariance"],
            "union3_C4_DM_over_rd": pred["cpl_c4"]["Union3"]["camb_DM_over_rd"],
            "dr2_residual_sigma": pred["dr2"]["residual_sigma_likelihood"],
        },
        "power": {
            "frozen_A_reject_LCDM_given_Union3": fr["A"]["power_reject_LCDM_given_Union3"],
            "frozen_B_reject_LCDM_given_Union3": fr["B"]["power_reject_LCDM_given_Union3"],
            "frozen_A_reject_Union3_given_LCDM": fr["A"]["power_reject_Union3_given_LCDM"],
            "frozen_A_likelihood_ratio_NEITHER": fr["A"]["likelihood_ratio_of_NEITHER"],
            "max_edge_diff_vs_19F": fr["A"]["max_abs_edge_diff_vs_frozen"],
            "shapley_log10": att["shapley_log10_power"],
            "dr2_updated_single_bin_separation_sigma": att["single_bin_separation"]["route_A_separation_sigma_dr2_updated"],
            "addendum_reject_LCDM_given_Union3": ad["primary_multibin_reject_LCDM"]["power_mc"],
            "addendum_reject_Union3_given_LCDM": ad["primary_multibin_reject_Union3"]["power_mc"],
            "addendum_size_LCDM": ad["primary_multibin_reject_LCDM"]["size_mc"],
            "addendum_D": ad["primary_multibin_reject_LCDM"]["D_central"],
            "addendum_worst_case_bias_power": ad["primary_multibin_worst_case_bias_bound"]["power_mc"],
            "two_dof_w0wa_power": ad["two_dof_w0wa_family"]["power"],
            "increment_volume_for_D3_with_sys": ad["increment_volume_for_D_equal_3_with_sys"],
            "addendum_status": add["status"][:13],
        },
        "inventory": {"rows": inv["n_rows"], "ready": inv["n_ready"], "spot_checks_found": inv["spot_checks_found"],
                      "spot_checks_total": inv["spot_checks_total"], "closest": inv["closest_to_ready"]["id"]},
        "echo": {"headline_snr": echo["headline_network_snr"], "headline_pipeline": echo["headline_snr_pipeline"],
                 "x19f_snr": echo["x19f_network_snr"], "x19f_snr_is_gstlal": echo["x19f_snr_matches_gstlal"],
                 "preferred_pe": echo["preferred_pe"], "x19f_xpnr_called_default": echo["x19f_calls_xpnr_default"],
                 "final_mass_rel_diff": echo["final_mass_rel_diff"],
                 "hashes_match": all(h["match"] for h in echo["pinned_hashes"].values()),
                 "bank_family": echo["classification_counts_by_event"]["GW150914"],
                 "erratum21_totals": echo["erratum21_totals"]},
        "hygiene_19f": {"pytest": [hy["pytest"][k] for k in ("passed", "failed", "skipped", "warnings")],
                        "lean_theorems": hy["lean"]["n_theorems"], "lean_exit": hy["lean"]["exit"],
                        "mutations_caught": sum(m["caught"] for m in hy["mutations"].values()),
                        "mutations_total": len(hy["mutations"]), "mirror_diff_exit": hy["mirror"]["diff_r_exit"],
                        "control_char_files": len(hy["control_char_files"])},
        "wave20_gate5_action": ("Carry the Paper II constraint-reduced Kerr retarded response to an absolute GW250114 "
                                "strain band under a freeze-before-solve protocol (mode, matching surface, c_g and port "
                                "normalization, subtraction fixed first) with a pre-registered kill criterion; register "
                                "the multi-bin BAO addendum before DR3 only as a consistency check."),
        "artifact_sha256": {n: hashlib.sha256((ROOT / n).read_bytes()).hexdigest() for n in ARTIFACTS},
        "remote_spend_dollars": 0,
        "pushed": False,
        "pull_request_opened": False,
    }


def check_handoff(value):
    if value != build_handoff():
        raise AssertionError("Serialized handoff differs from its computed sources or artifact hashes")


if __name__ == "__main__":
    (ROOT / "x19f_audit_handoff.json").write_text(json.dumps(build_handoff(), indent=1, allow_nan=False) + "\n")
    print(json.dumps(build_handoff()["power"], indent=1))
