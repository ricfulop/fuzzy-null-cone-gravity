"""Generate or validate the complete close-out handoff against the evidence files."""
import argparse
import csv
import json

from reproduce import HERE, TRUTHS, strict_json

VERDICT = "CONFIRMED AS CONDITIONAL-ONLY"
RECOMMENDATION = "HOLD (dormant archival test)"
MISSING = (
    "A renormalized, independently normalized dark stress with positive density, "
    "a separate dark and standard-matter Ward identity with a matched density template, "
    "and a monotone component entropy with rho_D_dot = -C S_D_dot and C > 0."
)
INTERVAL = (
    "The frozen text requires HOLD for intervals that straddle the threshold after the adaptive limit. "
    "The archived Lean Boolean classifier also needs the lower-bound information to implement that rule."
)


def evidence(name):
    return strict_json((HERE / name).read_text())


def expected_handoff():
    stats = evidence("recomputed.json")
    verification = evidence("verification.json")
    with (HERE / "findings.tsv").open(newline="") as source:
        findings = list(csv.DictReader(source, delimiter="\t"))
    tally = {severity: sum(row["severity"] == severity for row in findings)
             for severity in ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")}
    conditions = verification["desi_check"]
    mode_c = stats["mode_C"]
    null = mode_c["N_Lambda"]
    return {
        "audit": "Wave 22 X21E",
        "verdict": VERDICT,
        "recommendation": RECOMMENDATION,
        "definition_of_done": {"link": "Decoupled causal-diamond bonus link", "core_links_advanced": 0,
                               "derived_gate5_credit": False, "static_text_tracks_open": False},
        "missing_bridge": MISSING,
        "measurement_model": "CPL with A_L free and profiled, plus a matched standard-density template",
        "lean_open_premise": "hTmpl: standard template density equals true standard density",
        "dormant_test": {
            "status": "DORMANT",
            "trigger": "First public DESI DR3 BAO likelihood from data through Y6",
            "metadata_checked_utc": conditions["utc"],
            "dr3_bao_public": conditions["dr3_bao_public"],
            "program_threshold": stats["levels"]["program_threshold"],
            "K": stats["levels"]["K"],
            "cell_alpha": stats["levels"]["cell_alpha"],
            "operating_characteristics": "Mode C DR2-conditioned, fixed critical values",
            "underpowered": all(mode_c[t]["kill_rate"] < 0.5 for t in TRUTHS),
            "kill_power_by_truth": {truth: mode_c[truth]["kill_rate"] for truth in TRUTHS},
            "lambda_false_bridge_kill": null["kill_rate"],
            "lambda_false_bridge_kill_cp95": null["kill_cp95"],
            "lambda_test_false_rejection": null["lambda_rejection_rate"],
            "lambda_only_false_rejection": null["lambda_only_rate"],
            "mandatory_disclosure": (
                "Any release verdict carries the DR2-conditional null rates and, for any phantom statement, "
                "names the SN sample, states that A_L is free and profiled, and says 'not a detection'."
            ),
            "release_application": INTERVAL,
            "non_rejection": "A non-rejection supplies no confirmation of the added premises.",
        },
        "all_fresh_union3": {"Q_bounds": stats["mode_U"]["Q_bounds"],
                             "bridge_kill_bounds": stats["mode_U"]["kill_bounds"]},
        "calibration": {"pooled_corner_q_size_estimate": stats["size"]["pooled_rates"]["Q"],
                        "cell_alpha": stats["levels"]["cell_alpha"], "supremum_certified": False},
        "severity": tally,
        "remote_spend_usd": 0,
    }


def validate_handoff(candidate):
    """Exact JSON comparison preserves bool vs number and catches added or missing fields."""
    canon = lambda value: json.dumps(value, sort_keys=True, allow_nan=False)
    assert canon(candidate) == canon(expected_handoff())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    path = HERE / "wave23_handoff.json"
    if args.check:
        validate_handoff(evidence(path.name))
    else:
        path.write_text(json.dumps(expected_handoff(), indent=2, ensure_ascii=False, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
