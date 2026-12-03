"""Task 5: cost / width forecast at N = 8, 16, 32, 64 from the measured SU(2)-SU(4) runs.

Inputs (measured, this folder): results/mc_su{2,3,4}.json (HMC CPU seconds, trajectories, chains,
leapfrog cap, ESS, tau_int, variance) and results/p3_bootstrap.json / results/p4_bracket.json (widths).

Model (stated assumptions, not measurements):
  * per-gradient cost t(F) with F = N^2 - 1 (dense 2F x 2F Cholesky + inverse + the 4F x 2F x 2F
    contraction).  Two extrapolations: the measured local exponent between SU(3) and SU(4), and the
    asymptotic dense exponent 3;
  * leapfrog steps per trajectory n_lf(F) = n_lf(SU(4)) (F / 15)^(1/4)  (HMC step size ~ d^(-1/4));
  * tau_int stays at the measured ~1 trajectory, so ESS = 1e5 needs 2e5 chain-trajectories;
  * memory: one complex 2F x 2F matrix (16 bytes per entry) per chain for K.
No GPU job spec is written: the brief allows it only if P1-P4 all pass, and P4 does not.
"""
from __future__ import annotations

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(HERE, "results", name)) as fh:
        return json.load(fh)


def per_eval_seconds(d):
    nlf_avg = 0.5 * (max(1, d["n_leapfrog_max"] // 2) + d["n_leapfrog_max"])
    n_evals = (d["n_therm"] + d["n_traj"]) * d["n_chains"] * nlf_avg     # one gradient per leapfrog step
    return d["cpu_seconds"] / n_evals, nlf_avg


def forecast():
    mc = {N: load(f"mc_su{N}.json") for N in (2, 3, 4)}
    meas = []
    for N, d in mc.items():
        t, nlf = per_eval_seconds(d)
        o = d["observables"]["TrX1sq_over_N"]
        meas.append({"N": N, "F": N * N - 1, "matrix_size_2F": 2 * (N * N - 1), "real_dof_4F": 4 * (N * N - 1),
                     "cpu_seconds": d["cpu_seconds"], "per_gradient_seconds": t, "avg_leapfrog": nlf,
                     "tau_int": o["tau_int"], "ess": o["ess"], "variance": o["variance"],
                     "cpu_seconds_per_1e5_ess": d["cpu_seconds"] * 1e5 / o["ess"]})
    F3, F4 = meas[1]["F"], meas[2]["F"]
    k_local = math.log(meas[2]["per_gradient_seconds"] / meas[1]["per_gradient_seconds"]) / math.log(F4 / F3)
    t4 = meas[2]["per_gradient_seconds"]
    nlf4 = meas[2]["avg_leapfrog"]
    var = max(m["variance"] for m in meas)
    p3 = load("p3_bootstrap.json")
    p4 = load("p4_bracket.json")
    rows = []
    for N in (8, 16, 32, 64):
        F = N * N - 1
        nlf = nlf4 * (F / F4) ** 0.25
        out = {"N": N, "F": F, "matrix_size_2F": 2 * F, "leapfrog_per_traj": nlf,
               "memory_K_per_chain_GB": (2 * F) ** 2 * 16 / 1e9}
        for tag, k in (("local_exponent", k_local), ("dense_exponent_3", 3.0)):
            t = t4 * (F / F4) ** k
            cpu = 2e5 * nlf * t
            out[tag] = {"exponent": k, "per_gradient_seconds": t, "cpu_hours_for_ess_1e5": cpu / 3600.0}
        out["mc_std_error_at_ess_1e5"] = math.sqrt(var / 1e5)
        out["bracket_width_forecast"] = ("none: the SU(2) closure bootstrap does not exist beyond N = 2 and the "
                                         "general-N invariant relaxation already gives a certified SU(3) width of "
                                         f"{100 * p4['best_certified_su3']['rel_width_vs_mc']:.0f}% (target 5%)")
        rows.append(out)
    return {
        "measured": meas,
        "local_exponent_su3_su4": k_local,
        "forecast": rows,
        "bracket_widths_measured": {
            "su2_closure_L8_headline_rel": p3["criterion"]["headline_rel_width"],
            "su2_closure_L8_strict_rel": p3["criterion"]["strict_rel_width"],
            "su3_invariant_best_certified_rel_vs_mc": p4["best_certified_su3"]["rel_width_vs_mc"],
        },
        "gpu_job_spec": "withheld (P4 HOLD; the brief permits a spec only if P1-P4 all pass)",
        "assumptions": __doc__.split("Model (stated assumptions, not measurements):")[1].strip(),
    }


if __name__ == "__main__":
    print(json.dumps(forecast(), indent=1, allow_nan=False))
