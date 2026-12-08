"""Regenerate the numerical tables and figure or check the committed bytes."""
import argparse
import json
import math
import os
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

from architectures import architecture_a, architecture_b, architecture_c, d_budget, gate_controls
from sm import MP, PI, SMG, TIGHT, qcd_run, roots, sm_flow, summarize
from verdict import REQUIREMENTS, verdict

HERE = Path(__file__).resolve().parent


def normalized(value):
    """Round machine floats to 11 significant digits for portable audit tables."""
    if isinstance(value, dict):
        return {k: normalized(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [normalized(v) for v in value]
    return float(f"{value:.11g}") if isinstance(value, float) else value


def calculate():
    flows = {n: sm_flow(n) for n in range(-2, 3)}
    base = flows[0]
    baselines = {str(n): summarize(s) for n, s in flows.items()}
    tight = summarize(sm_flow(rtol=TIGHT))
    central = baselines["0"]
    qcd_stages, qcd = qcd_run()
    inv = 4*PI/base.sol(np.log(SMG))[:3]**2
    qcd["coupled_alpha3_MP"] = 1/(4*PI/base.y[2, -1]**2)
    qcd["coupled_alpha3_gravity_crossing_GeV"] = [
        math.exp(t) for t in roots(lambda t: base.sol(t)[2]**2/(4*PI)
                                  -(math.exp(t)/MP)**2/(4*PI), *base.t[[0, -1]])]
    baseline = {"top_sigma_flows": baselines,
                "Higgs_plus_minus_1_sigma": {str(i): summarize(sm_flow(higgs_sigma=i)) for i in [-1,1]},
                "relative_zero_scale_refinement": abs(tight["quartic_zeroes_GeV"][0]/
                                                       central["quartic_zeroes_GeV"][0]-1),
                "inverse_alpha_SMG": inv.tolist(), "alpha_SMG": (1/inv).tolist(),
                "inverse_alpha_triangle_SMG": [float(inv[i]-inv[j]) for i,j in [(0,1),(0,2),(1,2)]],
                "qcd": qcd}
    scalar, a = architecture_a(base, flows)
    b = architecture_b(base)
    c = architecture_c(base)
    d = d_budget(base)
    live = gate_controls()
    evidence = {name: dict.fromkeys(REQUIREMENTS, False) for name in "ABCD"}
    for name, ok in {
        "A": SMG < a["species_GeV_minimal_dof"],
        "B": b["M_GUT_below_ps_only_species_ceiling"],
        "C": all(row["closest_threshold_GeV"] < row["species_GeV"] for key, row in c.items()
                 if key != "dark_SU3"),
    }.items():
        # The gate records only a pass for an architecture-wide strict ceiling.
        # The local threshold comparisons remain in the architecture tables.
        assert ok
    resolved = (len(baselines) == 5 and len(a["mass_window_stress"]) == 180
                and len(c) == 6 and len(d) == 8 and b["max_inverse_alpha_residual"] < 1e-7
                and all(row["gate_status_for_scale_only_request"] == "FAIL_CLOSED_INVALID"
                        for row in live["unmatched_architectures"].values()))
    result = {"verdict": verdict(evidence, False, resolved), "gate_evidence": evidence,
              "all_classes_exactly_excluded": False, "controls_resolved": resolved,
              "D1": baseline, "A": a, "B": b, "C": c, "D": d, "D3": live}
    return result, (flows, qcd_stages, scalar)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--numerics-only", action="store_true")
    args = parser.parse_args()
    result, trajectories = calculate()
    encoded = (json.dumps(normalized(result), sort_keys=True, indent=2, allow_nan=False)+"\n").encode()

    def compare_or_write(path, content):
        if args.check:
            if path.read_bytes() != content:
                raise SystemExit(f"reproduction mismatch: {path.name}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)

    compare_or_write(HERE/"results.json", encoded)
    if not args.numerics_only:
        from make_figure import render
        for ext, content in render(result, trajectories).items():
            compare_or_write(HERE/f"scale_ladder.{ext}", content)
    print(result["verdict"])


if __name__ == "__main__":
    main()
