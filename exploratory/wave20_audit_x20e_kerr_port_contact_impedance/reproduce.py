"""Regenerate audit_results.json and wave21_audit_handoff.json (Audit X20E).

Usage: python3 -B reproduce.py   (about 40 s on one core; waits while the
1-minute load average is above 24). hygiene_20e.json is produced separately by
hygiene_20e.py on a detached checkout of 167a62c and is only read here.
"""

import os
import sys
import time

sys.dont_write_bytecode = True
for _k, _v in {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
               "TORCH_NUM_THREADS": "4", "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}.items():
    os.environ[_k] = _v

import numpy as np  # noqa: E402

import brown_york_own  # noqa: E402
import cubic_own  # noqa: E402
import gain_disk_own  # noqa: E402
import literature_checks  # noqa: E402
import port_scan_own  # noqa: E402
import provenance_20e  # noqa: E402
from common import BASE, FX19E, PRE_20E, RES_20E, X19E, pinned_json, read_json, write_json  # noqa: E402


def wait_for_load(limit=24.0):
    while os.getloadavg()[0] > limit:
        time.sleep(30)


def clean(obj):
    """Convert to strict-JSON-ready Python types."""
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return float(obj)
    return obj


SLOTS = ("(R_A/l_P)/kappa_H", "1/kappa_H", "R_A", "r_plus")
# Findings of this audit (report.md lists each one with its label).
SEVERITY = {"CRITICAL": 0, "MAJOR": 0, "MINOR": 5, "VERIFIED_PASS": 9, "OPEN": 3}


def handoff(res):
    gd, ps, by, cu, pv, lit = (res[k] for k in ("gain_disk", "port_scan", "brown_york", "cubic",
                                                 "provenance", "literature"))
    per_slot = ps["per_slot"]
    slot_need = {}
    for key, entry in per_slot.items():
        regime, slot = key.split("|", 1)
        if regime == "lead_g2":
            slot_need[slot] = {
                "min_log10_Lambda_need_band_peak": entry["min_log10_lambda_need_from_band_peak"],
                "min_log10_need_peak_minus_log10_s": entry["min_log10_need_peak_over_s"],
                "min_log10_Lambda_need_all_line": entry["min_log10_lambda_need_from_all_line_bound"],
                "rows_failing_every_lambda_at_samples": entry["rows_failing_every_lambda_at_samples"],
                "rows": entry["rows"]}
    ratios = [v["ratio_min"] for v in by.values()] + [v["ratio_max"] for v in by.values()]
    return {
        "schema": "wave20.audit_x20e.handoff.1",
        "audited_prereg_commit": PRE_20E,
        "audited_results_commit": RES_20E,
        "base_commit": BASE,
        "verdicts": {
            "a_prereg": "CLEAN",
            "b_boundary_ensemble": "NOT-SELECTED",
            "c_well_posedness_V2": "SCOPE-CHANGED",
            "d_gain_arithmetic_and_scan": "CONFIRMED",
            "e_outcome_class": pv["literal_outcome"]["outcome"],
            "f_recommendation": "RETIRE-scoped",
            "track20e_recommendation_was": "HOLD",
        },
        "headline": {
            "D_need_weakest_witness": gd["weakest_witness"]["D"],
            "D_need_largest_band": gd["largest_band"]["D"],
            "contact_0.003_abs_R": gd["contact_0.003_abs_R"],
            "port_counts": ps["counts"],
            "comparisons": ps["comparisons"],
            "lead_rows_failing_every_lambda": ps["lead_rows_failing_every_lambda"],
            "lead_rows": ps["lead_rows"],
            "all_rows_fail_every_lambda_at_samples": ps["all_rows_fail_every_lambda_at_samples"],
            "brute_force_log10_lambda_grid": ps["brute_force_lambda_grid"]["grid_log10"],
            "brown_york_ratio_range": [min(ratios), max(ratios)],
            "sigma_P_B6": cu["benchmark_B6"]["sigma_norm"],
            "sigma_P_B6_states": cu["benchmark_B6"]["states"],
            "pair_cost_floor": cu["kinematics"]["pair_min"],
            "boltzmann_passes_screen_all_samples": lit["boltzmann"]["all_pass_screen"],
            "boltzmann_min_ReZ_over_D_need": lit["boltzmann"]["min_ReZ_equiv_over_D_need"],
            "x19e_band_peak_need_max_abs_diff": res["x19e_per_slot_check"]["max_abs_diff"],
            "lead_rows_failing_by_sampled_hole": sum(
                ps["per_slot"][f"lead_g2|{s}"]["rows_with_hole_at_sampled_gain"] for s in SLOTS),
            "lead_rows_failing_by_phase_only": sum(
                ps["per_slot"][f"lead_g2|{s}"]["rows_failing_by_phase_only"] for s in SLOTS),
        },
        "track20e_hygiene": None if res["hygiene_20e"] is None else {
            "pytest": res["hygiene_20e"]["pytest_clean"]["counts"],
            "lean_theorems": res["hygiene_20e"]["lean"]["theorems"],
            "lean_no_axiom_lines": res["hygiene_20e"]["lean"]["no_axioms_lines"],
            "reproduce_returncode": res["hygiene_20e"]["reproduce"]["returncode"],
            "mutations_caught": [m["mutation"] for m in res["hygiene_20e"]["mutations"] if m["caught"]],
            "mutations_missed": [m["mutation"] for m in res["hygiene_20e"]["mutations"] if not m["caught"]],
        },
        "severity_tally": SEVERITY,
        "lambda_need_per_slot": slot_need,
        "lambda_clause_moot": ps["all_rows_fail_every_lambda_at_samples"],
        "retirement_scope": ("Paper II's present postulates do not determine a Kerr echo response; the only "
                             "reflective finite-surface choice it uses (Dirichlet) fails the gain screen for "
                             "every Lambda in the finite 19E surrogate. No claim about observed signals, no "
                             "general no-go for quantum gravity, no claim about extensions with new boundary data."),
        "reopen_trigger": ("A timelike boundary action, retarded state and source-to-flux map adopted into the "
                           "theory, with Lambda and Re Z0 derived and a matched GW250114 detectability floor."),
        "missing_postulate": ("A constraint-compatible timelike boundary action with a retarded state and a "
                              "canonical source-to-flux map (Lambda), fixing Re Z0 on the superradiant band."),
        "cheapest_gate5_class": "cosmo",
        "cheapest_gate5_computation": (
            "Derive, from the Paper I/II dark-entropy law, that the component is non-interacting in FRW "
            "with non-increasing energy density, so 1 + w >= 0 at every z (pen-and-paper plus a Lean sign "
            "certificate, negligible CPU); then a predeclared-threshold power run of 17F's frozen A_L-free "
            "CPL statistic on DESI DR2 plus each SN sample (about 1 local CPU core-hour, $0)."),
    }


def x19e_check(per_slot):
    """Band-peak Lambda need per slot against X19E's closest_orders_short (427b03c)."""
    theirs = pinned_json(X19E, FX19E + "audit_results.json")["per_slot"]
    out, worst = {}, 0.0
    for slot, regimes in theirs.items():
        for regime, entry in regimes.items():
            mine = per_slot[f"{regime}|{slot}"]["min_log10_lambda_need_from_band_peak"]
            diff = abs(mine - entry["closest_orders_short"])
            worst = max(worst, diff)
            out[f"{regime}|{slot}"] = {"x19e_closest_orders_short": entry["closest_orders_short"],
                                       "x19e_max_in_band_ReZ": entry["max_in_band_ReZ"],
                                       "mine_min_log10_need_band_peak": mine, "abs_diff": diff}
    return {"per_slot": out, "max_abs_diff": worst}


def run():
    wait_for_load()
    res = {}
    res["gain_disk"] = gain_disk_own.run()
    wait_for_load()
    ps = port_scan_own.run()
    ps.pop("_analysis", None)
    res["port_scan"] = ps
    wait_for_load()
    res["brown_york"] = brown_york_own.run()
    res["cubic"] = cubic_own.run()
    res["literature"] = literature_checks.run()
    res["provenance"] = provenance_20e.run()
    res["x19e_per_slot_check"] = x19e_check(ps["per_slot"])
    try:
        res["hygiene_20e"] = read_json("hygiene_20e.json")
    except FileNotFoundError:
        res["hygiene_20e"] = None
    res = clean(res)
    write_json("audit_results.json", res)
    write_json("wave21_audit_handoff.json", clean(handoff(res)))
    return res


if __name__ == "__main__":
    t0 = time.time()
    run()
    print(f"done in {time.time() - t0:.1f} s")
