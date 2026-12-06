"""Replay the archived measurements and verify the decision handoff."""
import argparse
import json
import math
from pathlib import Path
from statistics import fmean

from benchmark import METHODS, PhaseControl, main as simulate

HERE = Path(__file__).resolve().parent


def invalid_constant(value):
    raise ValueError(f"Non-JSON constant {value}")


def read_json(name):
    return json.loads((HERE / name).read_text(), parse_constant=invalid_constant)


def json_text(value):
    return json.dumps(value, allow_nan=False, indent=2, sort_keys=True) + "\n"


def summarize(rows, gate):
    """Score archived replicas with the predeclared gates."""
    measurements = iter(rows)
    cases = {}
    for case in gate["cases"]:
        control = PhaseControl(**case)
        cutoff = gate["tail_standard_deviations"] * math.sqrt(control.variance) + control.shift
        comparisons = {method.__name__: [] for method in METHODS}
        for maximum in gate["max_window_widths"]:
            width = cutoff / math.ceil(cutoff / maximum)
            for method in METHODS:
                row = next(measurements)
                if (row["case"], row["method"], row["width"], row["truth"]) != (
                    control.name, method.__name__, width, control.truth
                ):
                    raise ValueError("Measurement does not match frozen case or resolution")
                sizes = [len(row[key]) for key in ("replicates", "direct", "proposal_budgets")]
                if sizes != [len(gate["seeds"])] * 3 or any(n <= 0 for n in row["proposal_budgets"]):
                    raise ValueError("Measurement has an invalid replicate budget")
                error = math.sqrt(fmean((x / control.truth - 1) ** 2 for x in row["replicates"]))
                direct = math.sqrt(fmean((x / control.truth - 1) ** 2 for x in row["direct"]))
                gain = direct / error
                if not (math.isclose(error, row["relative_rmse"], rel_tol=1e-12)
                        and math.isclose(gain, row["rmse_gain"], rel_tol=1e-12)):
                    raise ValueError("Archived summary disagrees with sampled phases")
                comparisons[method.__name__].append({
                    "width": width,
                    "relative_rmse": error,
                    "direct_to_method_rmse": gain,
                    "oracle_relative_error": row["oracle_error"],
                })
        for name, resolutions in comparisons.items():
            oracle_pass = all(row["oracle_relative_error"] <= gate["max_relative_oracle_error"]
                              for row in resolutions)
            fine = resolutions[-1]
            passed = (oracle_pass and fine["relative_rmse"] <= gate["max_relative_rmse"]
                      and fine["direct_to_method_rmse"] >= gate["min_direct_to_method_rmse"])
            cases[f"{control.name}/{name}"] = {
                "truth": control.truth,
                "oracle_pass": oracle_pass,
                "sample_verdict": "PASS" if passed else "HOLD",
                "resolutions": resolutions,
            }
    if next(measurements, None) is not None:
        raise ValueError("Unexpected extra measurement")
    return {
        "scope": gate["scope"],
        "run_id": "b1f3c364-da79-4501-ab71-309d1bd5a028",
        "run_commit": "c7ae62cda55650d3e597e87eefd1b8aba2c3d595",
        "numerical_oracle_passes": sum(case["oracle_pass"] for case in cases.values()),
        "sample_passes": sum(case["sample_verdict"] == "PASS" for case in cases.values()),
        "case_method_pairs": len(cases),
        "verdict": "METHOD-PASS" if any(case["sample_verdict"] == "PASS"
                                        for case in cases.values()) else "HOLD",
        "cases": cases,
    }


def verify_handoff(candidate):
    expected = summarize(read_json("measurements.json"), read_json("design_gate.json"))
    if json_text(candidate) != json_text(expected):
        raise ValueError("Handoff differs from replay of archived measurements")
    return expected


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulate", action="store_true", help="Generate fresh synthetic measurements")
    args = parser.parse_args()
    if args.simulate:
        simulate()
    else:
        print(json_text(verify_handoff(read_json("handoff.json"))), end="")
