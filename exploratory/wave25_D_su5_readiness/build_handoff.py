#!/usr/bin/env python3
"""Write wave25_handoff.json from results.json and the frozen design_gate.json."""
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def _strict(name):
    raise ValueError("non-standard JSON constant: " + name)


def _load(path):
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=_strict)


def _sha(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def main():
    results = _load(os.path.join(HERE, "results.json"))
    central = results["boundaries"]["D_law_q34_spread_central"]
    dense = results["boundaries"]["D_law_dense_cubic"]
    handoff = {
        "lane": "wave25_D_su5_readiness",
        "owner": "@swift-quartz",
        "design_gate_sha256": _sha(os.path.join(HERE, "design_gate.json")),
        "results_sha256": _sha(os.path.join(HERE, "results.json")),
        "headline": {
            "pilot_overall": results["pilot_overall"],
            "production_overall": results["production_overall"],
            "phi5_min_spread": results["phi"]["phi5_min_spread"],
            "phi5_max_spread": results["phi"]["phi5_max_spread"],
            "c5_central_s_per_sweep": results["c5_s_per_sweep"]["D_law_q34_spread_central"],
            "c5_dense_s_per_sweep": results["c5_s_per_sweep"]["D_law_dense_cubic"],
            "tau_star_qualify_central": central["tau_star_qualify"],
            "tau_star_qualify_dense": dense["tau_star_qualify"],
            "tau_star_snr5_central": central["tau_star_snr5"],
            "n_post_burn_pilot_central": central["n_post_burn_7_15"],
            "q_34_spread": results["exponents"]["q_34_spread"],
            "per_sweep_cost_su4_spread": results["per_sweep_cost_s"]["su4_spread"],
        },
        "recommendation": (
            "Run the SU(5) pilot only as a single 7-15 leapfrog setting, 40 core-minutes per start "
            "(same 2 core-hour cap), with a tau_max checkpoint at 40 percent of the chunk. "
            "Stop as BLOCKED-MIXING if tau_max exceeds the dense boundary."),
        "honest_open_limits": [
            "No SU(5) sample was drawn; all SU(5) numbers are projections.",
            "tau_max is non-monotone in the stored ladder (1.2, 32.6, 5.8 for N = 2, 3, 4); SU(5) tau is unknown.",
            "SU(5) per-sample sd is assumed from the SU(3) or SU(4) measured values.",
            "phi5 extrapolates from two points (N = 3, 4); the two laws differ by about 7 percent.",
            "Mobility (radial traversals per half) and Ward checks are not modelled in the projection.",
            "No claim about large-N order, a Lorentzian direction, or (3+1)D expansion.",
        ],
        "remote_spend_usd": 0,
        "push_or_pr": "none",
    }
    with open(os.path.join(HERE, "wave25_handoff.json"), "w", encoding="utf-8") as handle:
        json.dump(handoff, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
