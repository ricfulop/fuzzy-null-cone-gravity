"""Generate Gate J deliverables. See report.md for physical premises."""
import argparse
import json
from math import log, pi
from pathlib import Path

from control_math import D, alpha_coeff, ads, bound_gate, junghans_bound, minkowski, pilot_gate
from e3_math import witness
from solver_math import ANC, ARCHIVE, ARCHIVE_SHA, full_control, leading_control

HERE = Path(__file__).resolve().parent
FREEZE = "96276c15c98f8c10edf651588af1f5830b10572e"
FINDINGS = {
    "J00": "VERIFIED_PASS", "J01": "VERIFIED_PASS", "J02": "OPEN",
    "J03": "MAJOR", "J04": "MINOR", "J05": "VERIFIED_PASS",
    "J06": "MAJOR", "J07": "MAJOR", "J08": "OPEN", "J09": "OPEN",
    "J10": "VERIFIED_PASS", "J11": "MINOR",
}


def dump(name, data):
    (HERE / name).write_text(json.dumps(data, allow_nan=False, indent=2, sort_keys=True) + "\n",
                             encoding="utf-8")


def budget_estimate():
    gs = 0.1
    low_action, high_action = [exponent * gs * log(10) / (2 * pi) for exponent in (33, 36)]
    return {
        "verdict": "OPEN",
        "h21_minus": 45,
        "H3_minus_rank": 92,
        "covering_cap": 40,
        "quotient_cap": 20,
        "unit_effective_coefficient_required_actions": [low_action, high_action],
        "illustrative_derivative_amplitude_ratio_10_to_100_gap": [
            gs * log(r) / (2 * pi) for r in (10, 100)
        ],
        "comparators": {
            "1912.10047": {"covering": 248, "gs": 1 / 6.856, "abs_W0": 2.037e-8},
            "2107.09064_main": {"covering": 112, "gs": 0.01112, "abs_W0": 6.46e-62},
            "2107.09064_alternative": {"covering": 83, "gs": 0.0036, "abs_W0": 1.13e-95},
            "2201.10581_eq_3_3": {"covering": 970, "gs": 1 / 26.5741, "abs_W0": 2.0769e-27},
        },
    }


def control_results():
    corrected, original = junghans_bound(56)
    rows = {}
    for label, euler_abs in (("shifted", 56), ("full", 96)):
        mink = [minkowski(gs, euler_abs) for gs in (0.1, 0.05, 0.03, 0.02, 0.01)]
        row = ads(0.1, euler_abs, mink[0])
        bulk_limit = (alpha_coeff(euler_abs, 1) / (4 * D))**(2 / 3)
        row["weak_coupling_tau_string_leading"] = bulk_limit
        row["weak_coupling_bare_gs_times_DBI"] = 2 * pi * (bulk_limit - 8 / 24)
        row["weak_coupling_fluxed_gs_times_DBI"] = 2 * pi * (bulk_limit + 1 - 8 / 24)
        rows[label] = {
            "tbrane_bound_corrected": junghans_bound(euler_abs)[0],
            "tbrane_bound_source": junghans_bound(euler_abs)[1],
            "minkowski_replay_rows": mink,
            "ads": row,
        }
    return {
        "tbrane_endpoint": "KILL_SCOPED",
        "bound_inputs": {
            "chi_hat": -56, "chi_X": -96, "O7_cubic": 20, "r_b": 2, "kappa_bbb": 4,
            "physical_kappa_small": 4, "active_small_count": 2, "effective_kappa_small": 1,
            "hidden_stack_N": 8, "p_b": 2, "f_b": 0.5, "effective_uplift_flux_factor": 4,
        },
        "reachability": {
            "synthetic_small": bound_gate(0.001, corrected),
            "synthetic_large": bound_gate(100, corrected),
            "missing": bound_gate(None, corrected),
            "model_I_reference_corrected_rounded": round(corrected, 4),
            "model_I_reference_original_rounded": round(original, 2),
            "synthetic_pilot_go": pilot_gate("FAIL", "OPEN", True, True),
            "synthetic_pilot_stop": pilot_gate("FAIL", "FAIL", True, True),
        },
        "rows": rows,
        "ads_verdict": "OPEN",
        "ads_item_verdicts": {
            "formal_saxion_and_small_axion_stationarity": "PASS",
            "physical_volumes": "OPEN",
            "inherited_W0_control": "FAIL",
            "unit_stretch_on_leading_branch": "FAIL",
            "full_alpha_prime_and_loop_control": "OPEN",
            "published_hidden_sector_hessian": "FAIL",
            "D_flat_alternative_and_all_moduli_hessian": "OPEN",
        },
        "bulk_axion_flat_with_zero_hidden_flux_and_only_two_E3_terms": True,
        "D_flat_B_equals_D5_over_2_room_covering_before_mobile_D3": 36,
        "flux_budget": budget_estimate(),
    }


def solver_choice(archive=None):
    replay = full_control(archive) if archive is not None else None
    return {
        "verdict": "NAMED", "arxiv": "2107.09064v3",
        "example": "section 6.1, 5-113-4627-main", "archive_url": ARCHIVE,
        "archive_sha256": ARCHIVE_SHA, "member_prefix": ANC,
        "pilot_cost_core_hours": [0.5, 1.0], "pilot_cost_includes": "frame ingest, periods, six F-terms and checks",
        "leading_replay": leading_control(),
        "full_finite_GV_replay": replay,
        "scope": "flux sector; finite supplied genus-zero GV series; no proof of omitted tails or integral monodromy",
    }


def handoff():
    inst = witness()
    control = control_results()
    solver = solver_choice()
    mu = control["rows"]["shifted"]
    full = control["rows"]["full"]
    verdicts = control["ads_item_verdicts"]
    return {
        "schema": 1, "track": "23E", "core_link": 3, "criterion": "C1",
        "gate": "J", "C1_status": "OPEN", "design_commit": FREEZE,
        "e3": {
            "verdict": inst["verdict"], "roots": inst["root_count_by_divisor"],
            "Ext": list(inst["ext_dims_each_root"]), "self_Ext1": inst["self_ext1"],
            "delta_S_over_2pi": inst["delta_S_over_2pi"], "root_sum": inst["root_sum"],
        },
        "tbrane": {"verdict": control["tbrane_endpoint"],
                   "corrected_Vs_ceiling": mu["tbrane_bound_corrected"],
                   "source_Vs_ceiling": mu["tbrane_bound_source"]},
        "ads": {
            "verdict": control["ads_verdict"], "grading": verdicts,
            "tau_small_E": [mu["ads"]["tau3_E"], full["ads"]["tau3_E"]],
            "Vs_at_inherited_ratios": [mu["ads"]["matched_reference_V_string"],
                                       full["ads"]["matched_reference_V_string"]],
            "covering_N_flux_cap": control["flux_budget"]["covering_cap"],
            "PFV_reach": control["flux_budget"]["verdict"],
            "next_computable_step": "Build primitive odd integral periods with known pairing. At a qualifying flux compute the orientifold-projected D5 open/closed obstruction map and test the Kähler correction and volume-axion lifts.",
        },
        "solver_control": {
            "verdict": solver["verdict"], "arxiv": solver["arxiv"], "example": solver["example"],
            "covering_Q": solver["leading_replay"]["covering_Q"],
            "g_s": solver["leading_replay"]["gs"],
            "abs_W0": solver["leading_replay"]["abs_W0"],
            "cost_core_hours": solver["pilot_cost_core_hours"],
        },
        "recommendation": pilot_gate("FAIL", control["ads_verdict"], True, solver["verdict"] == "NAMED"),
        "period_pilot_cap_core_hours": 8,
        "followup_search_cap_core_hours": 32,
        "stop_at_pilot_cap_without_frame": True,
        "stop_at_search_cap_without_PFV": True,
        "two_tier_C4": {"A": "OPEN", "B": "OPEN"},
        "severity_tally": {k: list(FINDINGS.values()).count(k)
                           for k in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")},
        "remote_spend_usd": 0, "push": False, "pull_request": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control-archive", type=Path, help="hash-locked arXiv source archive")
    args = parser.parse_args()
    dump("fluxed_e3.json", witness())
    dump("control.json", control_results())
    if args.control_archive or not (HERE / "solver_control_choice.json").is_file():
        dump("solver_control_choice.json", solver_choice(args.control_archive))
    dump("wave24_handoff.json", handoff())


if __name__ == "__main__":
    main()
