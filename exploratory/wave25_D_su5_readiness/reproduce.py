#!/usr/bin/env python3
"""Reproduce the SU(5) readiness projection from the stored Track 24I artifacts.

Reads only the six 24I files listed in design_gate.json, verifies each SHA-256
against the frozen gate, and writes results.json (RFC 8259, allow_nan=False).
No sampling is performed. Pure standard library, no numpy.
"""
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PILOT_CHUNK_S = 1200.0       # 20 core-minutes per chunk (24I next_step.md)
PRODUCTION_S = 86400.0       # 24 core-hours per start (24I next_step.md)
BURN = 600                   # warmup sweeps (24I design gate)
STRESS_TAU = 20.0            # frozen stress value from design_gate.json
SETTING_COST_FACTOR = 2.0    # 14-30 leapfrog setting, mean length 22 versus 11
SINGLE_SETTING_S = 2400.0    # alternative: one setting, 40 core-minutes per start


def _strict_constant(name):
    raise ValueError("non-standard JSON constant: " + name)


def load_json(path):
    with open(path, "r", encoding="utf-8") as handle:
        return json.load(handle, parse_constant=_strict_constant)


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_inputs(gate):
    paths, hashes = {}, {}
    for item in gate["inputs"]:
        path = os.path.join(gate["input_root"], item["file"])
        digest = sha256_file(path)
        if digest != item["sha256"]:
            sys.exit("input hash mismatch for " + item["file"])
        paths[item["id"]] = path
        hashes[item["id"]] = digest
    return paths, hashes


def dimension(n_color):
    return 16 * (n_color * n_color - 1)


def finite(value):
    if not math.isfinite(value):
        raise ValueError("non-finite value in results")
    return value


def block_size(tau_max):
    return max(50, math.ceil(20.0 * tau_max))


def qualifies(n_post, tau_max):
    return n_post >= 8 * block_size(tau_max)


def snr(phi, n_post, tau, sd):
    if n_post <= 0:
        return 0.0
    return phi * math.sqrt(n_post / (2.0 * tau)) / sd


def pilot_verdict(n_post, tau_max, snr_value):
    if not qualifies(n_post, tau_max):
        return "BLOCKED-MIXING"
    if snr_value < 2.0:
        return "NO-GO-SNR"
    if snr_value < 5.0:
        return "MARGINAL"
    return "QUALIFIES"


def sweeps_in(seconds, cost):
    return int(math.floor(seconds / cost))


def max_tau_for_qualification(n_post):
    blocks = n_post // 8
    if blocks < 50:
        return None
    return blocks / 20.0


def main():
    gate = load_json(os.path.join(HERE, "design_gate.json"))
    paths, hashes = verify_inputs(gate)

    results_24i = load_json(paths["24I_results"])
    dg24 = load_json(paths["24I_design_gate"])
    su4 = load_json(paths["24I_su4"])["chains"]
    cal = load_json(paths["24I_calibration"])
    su2, su3 = cal["su2"], cal["su3"]
    su4s, su4c = su4["su4_spread"], su4["su4_commuting"]

    # Per-sweep CPU cost: stored stage CPU seconds over target sweeps (burn included).
    target = {name: dg24["chains"][name]["target"]
              for name in ("su2", "su3", "su4_spread", "su4_commuting")}
    cpu = {"su2": su2["cpu_seconds"], "su3": su3["cpu_seconds"],
           "su4_spread": su4s["cpu_seconds"], "su4_commuting": su4c["cpu_seconds"]}
    cost = {name: finite(cpu[name] / target[name]) for name in cpu}

    dims = {"N2": dimension(2), "N3": dimension(3), "N4": dimension(4), "N5": dimension(5)}
    q23 = math.log(cost["su3"] / cost["su2"]) / math.log(dims["N3"] / dims["N2"])
    q34s = math.log(cost["su4_spread"] / cost["su3"]) / math.log(dims["N4"] / dims["N3"])
    q34c = math.log(cost["su4_commuting"] / cost["su3"]) / math.log(dims["N4"] / dims["N3"])
    d45 = dims["N5"] / dims["N4"]
    ratios = {
        "D_law_q23": d45 ** q23,
        "D_law_q34_commuting": d45 ** q34c,
        "D_law_q34_spread_central": d45 ** q34s,
        "D_law_dense_cubic": d45 ** 3.0,
        "N_law_planning_cubic": (5.0 / 4.0) ** 3,
    }
    c5 = {name: finite(cost["su4_spread"] * r) for name, r in ratios.items()}
    central, conservative = "D_law_q34_spread_central", "D_law_dense_cubic"

    # Sign decay: real part of the nominal phase mean at N = 3 and N = 4.
    phi3 = su3["nominal"]["phase"][0]
    phi4s = su4s["nominal"]["phase"][0]
    phi4c = su4c["nominal"]["phase"][0]

    def phi5_laws(phi4):
        slope_d = (math.log(phi4) - math.log(phi3)) / (15 - 8)
        law_a = math.exp(math.log(phi4) + slope_d * (24 - 15))
        slope_n = math.log(phi4) - math.log(phi3)
        law_b = math.exp(math.log(phi4) + slope_n * (5 - 4))
        return law_a, law_b

    a_s, b_s = phi5_laws(phi4s)
    a_c, b_c = phi5_laws(phi4c)
    phi5_min = min(a_s, b_s)
    phi5_max = max(a_s, b_s)

    # Per-sample standard deviation from the measured SE and autocorrelation.
    tau_su4s = max(su4s["tau"].values())
    tau_su3 = max(su3["tau"].values())
    tau_phase_su4s = su4s["tau"]["phase_real"]
    tau_phase_su3 = su3["tau"]["phase_real"]
    n_su4s = su4s["measurements"]
    n_su3 = su3["measurements"]
    se_su4s = su4s["nominal"]["phase_se"]
    se_su3 = su3["nominal"]["phase_se"]
    sd_su4s = se_su4s * math.sqrt(n_su4s / (2.0 * tau_phase_su4s))
    sd_su3 = se_su3 * math.sqrt(n_su3 / (2.0 * tau_phase_su3))
    sd_cons = max(sd_su4s, sd_su3)

    tau_scen = {
        "measured_su4_spread": tau_su4s,
        "stress_20": STRESS_TAU,
        "measured_su3": tau_su3,
    }

    # Pilot (7-15 setting, 20 core-minute chunks) for every cost x mixing scenario.
    pilot_rows = []
    for cname, cval in c5.items():
        for tname, tau in tau_scen.items():
            sweeps = sweeps_in(PILOT_CHUNK_S, cval)
            n_post = sweeps - BURN
            s_val = snr(phi5_min, n_post, tau, sd_cons)
            pilot_rows.append({
                "cost_law": cname,
                "tau_scenario": tname,
                "tau_max": tau,
                "c5_s_per_sweep": cval,
                "sweeps_per_chunk": sweeps,
                "n_post_burn": n_post,
                "block_size": block_size(tau),
                "qualifies_on_blocks": qualifies(n_post, tau),
                "snr_min_phi_sd_conservative": s_val,
                "verdict": pilot_verdict(n_post, tau, s_val),
            })

    def row(cname, tname):
        return next(r for r in pilot_rows if r["cost_law"] == cname and r["tau_scenario"] == tname)

    at_measured_central = row(central, "measured_su4_spread")["verdict"] == "QUALIFIES"
    at_measured_dense = row(conservative, "measured_su4_spread")["verdict"] == "QUALIFIES"
    ready_at_measured = at_measured_central and at_measured_dense
    ready_all = ready_at_measured and all(
        row(central, t)["verdict"] == "QUALIFIES" and row(conservative, t)["verdict"] == "QUALIFIES"
        for t in ("stress_20", "measured_su3"))
    if ready_all:
        pilot_overall = "READY"
    elif ready_at_measured:
        pilot_overall = "CONDITIONAL"
    else:
        pilot_overall = "NOT-READY"

    # Production (24 core-hours per start) for every mixing scenario under the conservative cost law.
    production_rows = []
    cval = c5[conservative]
    sweeps_prod = sweeps_in(PRODUCTION_S, cval)
    n_prod = sweeps_prod - BURN
    for tname, tau in tau_scen.items():
        s_val = snr(phi5_min, n_prod, tau, sd_cons)
        production_rows.append({
            "tau_scenario": tname,
            "tau_max": tau,
            "n_post_burn": n_prod,
            "block_size": block_size(tau),
            "qualifies_on_blocks": qualifies(n_prod, tau),
            "snr_min_phi_sd_conservative": s_val,
            "verdict": pilot_verdict(n_prod, tau, s_val),
        })
    production_overall = ("PROD-ADEQUATE" if all(r["verdict"] == "QUALIFIES" for r in production_rows)
                          else "PROD-BINDING")

    # Design alternatives at the central and conservative cost laws.
    alternatives = {}
    for label, seconds, factor in (
            ("pilot_14_30_setting", PILOT_CHUNK_S, SETTING_COST_FACTOR),
            ("pilot_single_setting_40min", SINGLE_SETTING_S, 1.0)):
        alternatives[label] = {}
        for cname in (central, conservative):
            cost_value = c5[cname] * factor
            n_post = sweeps_in(seconds, cost_value) - BURN
            alternatives[label][cname] = {
                "c_s_per_sweep": cost_value,
                "n_post_burn": n_post,
                "tau_star_qualify": max_tau_for_qualification(n_post),
                "tau_star_snr5": finite(n_post * phi5_min ** 2 / (50.0 * sd_cons ** 2)),
            }

    boundaries = {}
    for cname in (central, conservative):
        n_post = sweeps_in(PILOT_CHUNK_S, c5[cname]) - BURN
        boundaries[cname] = {
            "n_post_burn_7_15": n_post,
            "tau_star_qualify": max_tau_for_qualification(n_post),
            "tau_star_snr5": finite(n_post * phi5_min ** 2 / (50.0 * sd_cons ** 2)),
        }

    tau_ladder = {
        "N2_su2": max(cal["su2"]["tau"].values()),
        "N3_su3": tau_su3,
        "N4_su4_spread": tau_su4s,
        "N4_su4_commuting": max(su4c["tau"].values()),
    }

    output = {
        "lane": gate["lane"],
        "pilot_overall": pilot_overall,
        "production_overall": production_overall,
        "reading_of_precedence": "BLOCKED-MIXING precedes NO-GO-SNR, because 24I NO-GO applies only to a qualified chain",
        "input_sha256": hashes,
        "reported_24i_verdict": results_24i["verdict"],
        "per_sweep_cost_s": cost,
        "per_sweep_targets": target,
        "exponents": {"q_23": q23, "q_34_spread": q34s, "q_34_commuting": q34c, "q_dense": 3.0},
        "dimensions": dims,
        "c5_s_per_sweep": c5,
        "phi": {
            "N3": phi3, "N4_spread": phi4s, "N4_commuting": phi4c,
            "phi5_law_A_spread": a_s, "phi5_law_B_spread": b_s,
            "phi5_law_A_commuting": a_c, "phi5_law_B_commuting": b_c,
            "phi5_min_spread": phi5_min, "phi5_max_spread": phi5_max,
        },
        "sd": {"sd_su4_spread": sd_su4s, "sd_su3": sd_su3, "sd_conservative": sd_cons},
        "tau": {"scenarios": tau_scen, "ladder": tau_ladder,
                "phase_real_su4_spread": tau_phase_su4s, "phase_real_su3": tau_phase_su3},
        "pilot_rows_7_15": pilot_rows,
        "production_rows": production_rows,
        "alternatives": alternatives,
        "boundaries": boundaries,
    }
    out_path = os.path.join(HERE, "results.json")
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(output, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
    print(json.dumps({"pilot_overall": pilot_overall, "production_overall": production_overall},
                     sort_keys=True))


if __name__ == "__main__":
    main()
