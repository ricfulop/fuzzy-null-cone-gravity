"""Audit X19E: regenerate every audit output from the auditor's own code.

    python3 -B reproduce.py            fast stages (calibration, edges/UV/M1, figure, results)
    python3 -B reproduce.py --all      also the slow stages (Kerr MST gains ~17 CPU-min,
                                       convergence, 8,064-row response recomputation)
    python3 -I -B posterior_audit.py <PEDataRelease.hdf5>   (probe 6; needs the download)

Each stage waits while the 1-minute load average is above 24. Thread caps are set before
NumPy loads. Outputs are strict JSON (allow_nan=False) with sorted keys, so a rerun is
byte-identical apart from logs.
"""

import json
import math
import os
import sys
import time
from pathlib import Path

for _name, _cap in {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                    "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1",
                    "PYTHONDONTWRITEBYTECODE": "1"}.items():
    os.environ[_name] = _cap
sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
LOAD_LIMIT = 24.0
EDGE_CUTOFFS = (26, 40, 60, 80, 104, 112)
DARK_CUTOFFS = (26, 40, 60, 80)
RANK_GROWTH = (32, 64, 128)
STAR_K = (10, 20, 40, 80, 160, 320)


def wait_for_load(stage):
    while os.getloadavg()[0] > LOAD_LIMIT:
        print(f"{stage}: waiting, load {os.getloadavg()[0]:.1f}", flush=True)
        time.sleep(30)
    print(f"{stage}: start, load {os.getloadavg()[0]:.1f}", flush=True)


def write_json(name, value):
    (ROOT / name).write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def read_json(name):
    return json.loads((ROOT / name).read_text())


def stage_calibration():
    from benchmark_own import pair_table, run, sigma_norms
    from wigner_own import sixj_sq, threej000_sq
    out = run()
    ref = read_json("inputs/calibration_42eb74a.json")
    ref_norms = {e["B"]: e["norm"] for e in ref["budgets"]}
    mine = sigma_norms(pair_table(), budgets=tuple(sorted(ref_norms)))
    out["all_budgets"] = {str(b): {"own": mine[b], "19e": ref_norms[b]} for b in sorted(ref_norms)}
    out["max_abs_difference_vs_19e"] = max(abs(mine[b] - ref_norms[b]) for b in ref_norms)
    out["dimension_19e"] = ref["dimension"]
    # exact spot values of the auditor's own symbols (Edmonds tables)
    out["spot_values"] = {
        "6j(2,2,2;2,2,2)": [sixj_sq(4, 4, 4, 4, 4, 4)[0], str(sixj_sq(4, 4, 4, 4, 4, 4)[1])],
        "6j(1,1,1;1,1,1)": [sixj_sq(2, 2, 2, 2, 2, 2)[0], str(sixj_sq(2, 2, 2, 2, 2, 2)[1])],
        "3j(2,2,2;000)^2": str(threej000_sq(2, 2, 2)),
    }
    write_json("calibration_audit.json", out)
    return out


def stage_edges():
    from edge_own import Lift, star_shift, vacuum_pair_uv
    ref = read_json("inputs/edge_and_uv_42eb74a.json")
    ref_edge = {r["B_ext"]: r for r in ref["rows"]}
    ref_uv = {r["B_ext"]: r for r in ref["vacuum_pair_uv"]}
    rows = []
    for cutoff in EDGE_CUTOFFS:
        wait_for_load(f"edge {cutoff}")
        lift = Lift(cutoff)
        edge, residue = lift.edge()
        rows.append({"B_ext": cutoff, "edge": edge, "probe_residue": residue,
                     "lifted_pairs": int(len(lift.active)),
                     "edge_19e": ref_edge[cutoff]["edge"],
                     "abs_difference": abs(edge - ref_edge[cutoff]["edge"])})
    dark = []
    for cutoff in DARK_CUTOFFS:
        wait_for_load(f"dark edge {cutoff}")
        lift = Lift(cutoff, include_dark=True)
        edge, _ = lift.edge()
        bright = [r["edge"] for r in rows if r["B_ext"] == cutoff][0]
        dark.append({"B_ext": cutoff, "edge_with_dark_pairs": edge, "shift": edge - bright,
                     "lifted_pairs": int(len(lift.active))})
    wait_for_load("direct check")
    small = Lift(14)
    dim, e0, res = small.direct()
    schur_edge, schur_res = small.edge()
    uv = []
    for cutoff in EDGE_CUTOFFS:
        chi0, sub = vacuum_pair_uv(cutoff)
        uv.append({"B_ext": cutoff, "chi0": chi0, "subtracted": sub,
                   "chi0_19e": ref_uv[cutoff]["chi0"], "subtracted_19e": ref_uv[cutoff]["subtracted_ImZ"]})
    growth = []
    for rank in RANK_GROWTH:
        wait_for_load(f"vacuum UV rank {rank}")
        chi0, sub = vacuum_pair_uv(160, rank=rank)
        growth.append({"N": rank, "B_ext": 160, "chi0": chi0, "subtracted": sub})
    star = []
    for k in STAR_K:
        shift, ang = star_shift(k)
        star.append({"K": k, "shift": shift, "shift_over_g2K": shift / (0.08 ** 2 * k),
                     "angular_2_2_2": ang})
    out = {"edges": rows, "dark_inclusive": dark,
           "direct_B14": {"dimension": dim, "edge_direct": e0, "edge_schur": schur_edge,
                          "residue_direct": res, "residue_schur": schur_res,
                          "edge_19e": ref["direct"]["edge"]},
           "vacuum_uv": uv, "vacuum_uv_rank_growth": growth, "m1_star": star,
           "max_edge_difference_vs_19e": max(r["abs_difference"] for r in rows),
           "max_dark_shift": max(abs(d["shift"]) for d in dark)}
    write_json("edge_audit.json", out)
    return out


def stage_slow():
    import kerr_convergence
    import kerr_gains
    wait_for_load("Kerr MST gains")
    kerr_gains.main()
    wait_for_load("MST convergence")
    kerr_convergence.main()
    wait_for_load("response rows")
    import response_audit
    rows, stats, n_imag = response_audit.run()
    response_audit.write_rows(rows, ROOT / "response_rows_own.csv.gz")
    write_json("response_audit.json", response_audit.summarize(rows, stats, n_imag))


def kerr_comparison():
    mine = read_json("kerr_gains_own.json")
    ref = read_json("inputs/kerr_and_gain_42eb74a.json")["witnesses"]
    label = {"median": "GW250114_median", "spin_lo_mass_lo": "GW250114_spin_lo",
             "spin_lo_mass_hi": "GW250114_spin_lo", "spin_hi_mass_lo": "GW250114_spin_hi",
             "spin_hi_mass_hi": "GW250114_spin_hi"}
    out = {}
    for key, r in sorted(ref.items()):
        event, draw, mode = key.split("/")
        spin = label[draw] if event.startswith("GW250114") else event
        m = mine["spins"][spin]["modes"][mode]
        out[key] = {"own_best_gain": m["best_gain"], "own_best_fraction": m["best_fraction"],
                    "gain_19e": r["best_gain_refined"], "guard_19e": r["guard"],
                    "abs_difference": abs(m["best_gain"] - r["best_gain_refined"]),
                    "sample_max_abs_difference": max(abs(a - s["gain"]) for a, s in
                                                     zip(r["sample_gains"], m["samples"])),
                    "own_band_peak_gain": m["band_max"]["gain"],
                    "own_band_peak_fraction": m["band_max"]["fraction"],
                    "own_convergence_delta": m["convergence_delta"],
                    "D_need_witness": (m["best_gain"] - 1) / (m["best_gain"] + 1),
                    "D_need_band": (m["band_max"]["gain"] - 1) / (m["band_max"]["gain"] + 1)}
    return out


def stage_results():
    """Audit results and the Wave 20 handoff, both recomputed from the stage outputs."""
    cal = read_json("calibration_audit.json")
    edge = read_json("edge_audit.json")
    resp = read_json("response_audit.json")
    post = read_json("posterior_audit.json")
    hyg = read_json("hygiene_19e.json")
    kerr = kerr_comparison()
    weakest = min(kerr.values(), key=lambda r: r["own_best_gain"])
    slots = {}
    for key, rec in resp["per_slot"].items():
        regime, slot = key.split("|")
        slots.setdefault(slot, {})[regime] = rec
    verdicts = {
        "a_preregistration": "CLEAN",
        "b_calibration_response": "CONFIRMED",
        "c_gain_screen": "CONFIRMED_8064_OF_8064_ROBUST",
        "d_decision": "OPEN",
        "e_wave20_matching": "PARTLY_DECISIVE",
        "f_recommendation": "HOLD",
    }
    results = {
        "audit": "X19E cross-family audit of Wave 19 Track 19E",
        "audited_commits": {"freeze": "2baf373254d51c4958e98fa063d7e77756984d1b",
                            "results": "42eb74a65db0345f8bb5551a34200c0c7987fd15",
                            "hygiene_followup": "84b24aca74345bd61456e142de537f4b0aa74459"},
        "verdicts": verdicts,
        "calibration": {"sigma_norm_B6_capped": cal["capped_j6_k19"]["norms"]["6"],
                        "sigma_norm_B6_natural_caps": cal["natural_caps_j31_kBext"]["norms"]["6"],
                        "dimension_capped": cal["capped_j6_k19"]["dimension"],
                        "max_abs_difference_vs_19e": cal["max_abs_difference_vs_19e"]},
        "edges": {"B_ext": [r["B_ext"] for r in edge["edges"]],
                  "edge": [r["edge"] for r in edge["edges"]],
                  "max_abs_difference_vs_19e": edge["max_edge_difference_vs_19e"],
                  "max_dark_pair_shift": edge["max_dark_shift"],
                  "m1_star_shift_over_g2K": [s["shift_over_g2K"] for s in edge["m1_star"]]},
        "kerr": {"max_best_gain_difference_vs_19e": max(r["abs_difference"] for r in kerr.values()),
                 "max_sample_gain_difference_vs_19e": max(r["sample_max_abs_difference"]
                                                          for r in kerr.values()),
                 "max_convergence_delta": max(r["own_convergence_delta"] for r in kerr.values()),
                 "weakest_witness_gain": weakest["own_best_gain"],
                 "weakest_D_need_witness": weakest["D_need_witness"],
                 "largest_D_need_band": max(r["D_need_band"] for r in kerr.values()),
                 "witnesses": kerr},
        "response": {k: resp[k] for k in ("row_count", "lead_rows", "stress_rows",
                                          "lead_fail_exact_bound", "stress_fail_witness", "all_fail",
                                          "status_agrees_with_19e", "max_all_line_upper_lead",
                                          "min_guarded_margin_above_unity", "max_guard",
                                          "imag_rows_recomputed")},
        "response_max_relative_difference_vs_19e": resp["max_relative_difference_vs_19e"],
        "per_slot": slots,
        "posterior": {"bitwise_match": post["primary_matches_19e_bitwise"],
                      "samples_sha256_match": post["interleaved_samples_sha256_matches_19e"],
                      "spin_quantiles": post["primary_quantiles"]["final_spin"],
                      "spin_gate": post["x19f_spin_gate"]["primary"]},
        "hygiene_19e": hyg,
    }
    write_json("audit_results.json", results)
    handoff = {
        "audit": "X19E",
        "verdict": "OPEN",
        "recommendation": "HOLD",
        "derived_echo_injection_eligible": False,
        "on_source_search": False,
        "orders_short_by_slot_all_line_bound": {
            slot: math.log10(results["kerr"]["weakest_D_need_witness"] /
                             rec["lead_g2"]["max_all_line_upper"]) for slot, rec in sorted(slots.items())},
        "damping_needed": {"weakest_witness": results["kerr"]["weakest_D_need_witness"],
                           "largest_band": results["kerr"]["largest_D_need_band"]},
        "max_all_line_absorption_upper": resp["max_all_line_upper_lead"],
        "min_guarded_margin_above_unity": resp["min_guarded_margin_above_unity"],
        "edge_B_ext_112": edge["edges"][-1]["edge"],
        "gw250114_spin_quantiles": post["primary_quantiles"]["final_spin"],
        "x19f_spin_gate_passes": post["x19f_spin_gate"]["primary"]["interval_in_gate"],
        "wave20": {
            "fixes": ["overlap Lambda (cost units to unit Kerr flux)", "bare contact impedance Z0",
                      "first nonzero on-shell cubic matrix element (c_g)",
                      "map slot lambda if the matching names the boundary clock"],
            "leaves_open": ["Q_* (free in Paper II)", "physical rotating generator (bare lift unbounded below, M1)",
                            "regulator removal along B = s Q_*", "constrained-scalar treatment",
                            "well-posed boundary data at a near-horizon surface"],
            "decisive_input": "Re Z0 on the gain band versus D_need; a reactive Z0 keeps every slot failing",
            "cpu_estimate": "minutes (analytic matching plus a few MST evaluations)",
        },
    }
    write_json("wave20_audit_handoff.json", handoff)
    return results, handoff


def stage_figure():
    import figure_orders
    figure_orders.main()


def main(argv):
    if "--all" in argv:
        stage_slow()
    wait_for_load("calibration")
    stage_calibration()
    stage_edges()
    wait_for_load("results")
    stage_results()
    stage_figure()
    print("done", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
