"""Rebuild independent audit numbers from local inputs on CPU."""
import os
import time

for name, value in {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2",
                    "MKL_NUM_THREADS": "2", "TORCH_NUM_THREADS": "4",
                    "ELAN_OFFLINE": "1", "PYTHONDONTWRITEBYTECODE": "1"}.items():
    os.environ[name] = value

from collections import Counter
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from spectrum import BUDGETS, G, PROBE_COST, CondensedBudgetSix, Lift, pairs, published_replay

HERE = Path(__file__).resolve().parent
EVENT_GRIDS = {"GW150914": "grid_069_7ae8031.json", "GW190519_153544": "grid_079_7ae8031.json"}
CHANNELS = ("2,2", "2,1", "3,3")
COUPLINGS = (0.0, 0.04, 0.08, 0.16, 0.32)
MASS_LENGTH = 1476.625  # nominal G M_sun/c², metres
PLANCK_LENGTH = 1.616255e-35  # metres


def load(name):
    return json.loads((HERE / "inputs" / name).read_text())


def wait_for_load():
    while os.getloadavg()[0] > 24:
        print(f"Waiting on 1-minute load {os.getloadavg()[0]:.1f}", flush=True)
        time.sleep(30)


def kerr():
    template = load("events_7ae8031.json")
    gains = load("principle_582dc8e.json")
    bank = load("bank_37eb226.json")
    events = {}
    global_max = {"geometric": None, "stress": None}
    for name, remnant in template["remnants"].items():
        a = remnant["a"]
        mass = remnant["Mf_source_Msun"] * MASS_LENGTH
        horizon_separation_over_2m = math.sqrt((1 - a) * (1 + a))
        radius = 1 + horizon_separation_over_2m
        areal = math.sqrt(radius**2 + a**2)
        s = math.pi * (areal * mass / PLANCK_LENGTH)**2
        omega = a / (radius**2 + a**2)
        surface_gravity = horizon_separation_over_2m / (radius**2 + a**2)
        scales = {"r_plus": radius, "areal": areal, "modular": 1 / surface_gravity,
                  "stress": areal * mass / (PLANCK_LENGTH * surface_gravity)}
        grid = load(EVENT_GRIDS[name])
        grid_gain = max(math.hypot(*r["R_bh"]) for r in grid["rows"] if 0 < r["omega"] < 2 * omega)
        port = {}
        for channel in CHANNELS:
            m = int(channel.split(",")[1])
            bands = {"gain": (0, m * omega), "echo": remnant["template_frequency_band"]}
            if channel == "2,2":
                overtone_real, overtone_imag = remnant["omega_220"]
                bands["ringdown"] = (overtone_real - 3 * abs(overtone_imag),
                                     overtone_real + 3 * abs(overtone_imag))
            maps = {}
            for scale, factor in scales.items():
                maps[scale] = {}
                for band, (omega_lo, omega_hi) in bands.items():
                    nu = [factor * (value - m * omega) for value in (omega_lo, omega_hi)]
                    max_abs = max(map(abs, nu))
                    row = {"nu": nu, "z_carrier": [PROBE_COST + x for x in nu],
                           "nu_max_abs": max_abs, "Q_c_envelope": (PROBE_COST + max_abs) / s,
                           "Q_c_signed_union": (PROBE_COST + max(nu)) / s}
                    maps[scale][band] = row
                    key = "stress" if scale == "stress" else "geometric"
                    ranking = row["Q_c_envelope"]
                    if global_max[key] is None or ranking > global_max[key]["Q_c_envelope"]:
                        global_max[key] = dict(row, event=name, channel=channel, scale=scale, band=band)
            gain = gains[name][channel]["numerical_barrier_gain"]
            port[channel] = {"maps": maps, "b": gain, "margin": 1 - gain,
                             "gamma_min": (gain - 1) / (gain + 1),
                             "gamma_max": (gain + 1) / (gain - 1)}
        events[name] = {"s": s, "log10_s": math.log10(s), "a": a, "scales_in_M": scales,
                        "g_per_cg": 4 * math.sqrt(2) * math.pi / math.sqrt(s),
                        "grid_b_22": grid_gain, "channels": port}
    return {"events": events, "Q_c": global_max, "bank": dict(Counter(row["use"] for row in bank["rows"]))}


def verify_pair_rules():
    out = {}
    for capped in (True, False):
        _, _, _, _, energies, vertices = pairs(32, 26, capped=capped)
        rows = []
        for b in BUDGETS:
            keep = energies > b + 1e-12
            e = energies[keep]
            weight = (G * vertices[keep])**2
            offset = e.min() - 0.5
            eta = np.array([1e-3, 1e-6, 1e-9])
            lorentz = np.sum(weight[:, None] * eta / ((offset - e[:, None])**2 + eta**2), axis=0)
            rows.append({"B": b, "edge": float(e.min()),
                         "box_mass_below_edge": float(weight[np.abs(offset - e) < 0.25].sum()),
                         "lorentz_below_edge": lorentz.tolist()})
        out["capped" if capped else "uncapped"] = rows
    return out


def lift_scan(port):
    rows = []
    envelope_hi = max(
        band["z_carrier"][1]
        for event in port["events"].values() for c in event["channels"].values()
        for k, maps in c["maps"].items() if k != "stress" for band in maps.values()
    )
    envelope_lo = min(
        band["z_carrier"][0]
        for event in port["events"].values() for c in event["channels"].values()
        for k, maps in c["maps"].items() if k != "stress" for band in maps.values()
    )
    gain_lo = min(
        maps["gain"]["z_carrier"][0]
        for event in port["events"].values() for c in event["channels"].values()
        for k, maps in c["maps"].items() if k != "stress"
    )
    for cutoff in (26, 40, 60, 80):
        wait_for_load()
        print(f"Building the rank 32 lift at extended cost {cutoff}", flush=True)
        table = pairs(32, cutoff)
        for budget in (6, 14, 24):
            lift = Lift(table, budget, cutoff)
            for g in COUPLINGS:
                bottom, bright_edge, weight = lift.edge(g)
                rows.append({"B": budget, "B_ext": cutoff, "g": g, "edge": bottom,
                             "edge_minus_carrier_max": bottom - envelope_hi,
                             "lowest_coupled_block_eigenvalue": bright_edge,
                             "probe_residue_at_coupled_block_edge": weight,
                             "eigenvalues_in_carrier_envelope_count_with_multiplicity":
                                 lift.inertia(envelope_hi, g) - lift.inertia(envelope_lo, g),
                             "eigenvalues_in_open_gain_envelope_count_with_multiplicity":
                                 lift.inertia(PROBE_COST, g) - lift.inertia(gain_lo + 1e-10, g),
                             "n_pair_Q": len(lift.d2) + len(lift.isolated),
                             "n_triple_Q": len(lift.d3)})
    small = Lift(pairs(32, 14), 6, 14)
    eigenvalues, eigenvectors = np.linalg.eigh(small.full_matrix(G).toarray())
    small_edge, _, small_weight = small.edge(G)
    probe = np.pad(G * small.probe, (0, len(small.d3)))
    expectation = float(abs(eigenvectors[:, 0] @ probe)**2)
    assert abs(small_edge - eigenvalues[0]) < 1e-10
    assert abs(small_weight - expectation) < 1e-10
    assert small.inertia(8.201, G) == int(np.count_nonzero(eigenvalues < 8.201) + np.count_nonzero(small.isolated < 8.201))

    # Explicit placement of a probe-bright pole inside an actual signed
    # superradiant port window. g is varied as a free model parameter.
    gain_band = port["events"]["GW150914"]["channels"]["2,2"]["maps"]["modular"]["gain"]["z_carrier"]
    target = sum(gain_band) / 2
    lift = Lift(pairs(32, 80), 6, 80)
    crossing_g = brentq(lambda g: lift.edge(g)[0] - target, 0.0, 4.0, xtol=1e-12)
    edge, _, weight = lift.edge(crossing_g)
    del lift
    fixed_g_extension = []
    for cutoff in (26, 104, 112):
        wait_for_load()
        print(f"Summing triples at B=6 and extended cost {cutoff}", flush=True)
        condensed = CondensedBudgetSix(pairs(32, cutoff), cutoff)
        endpoint, residue = condensed.lowest_bright(G)
        fixed_g_extension.append({"B_ext": cutoff, "edge": endpoint, "probe_residue": residue})
        del condensed
    explicit = next(r for r in rows if (r["B"], r["B_ext"], r["g"]) == (6, 26, G))
    assert abs(explicit["edge"] - fixed_g_extension[0]["edge"]) < 1e-10
    assert abs(explicit["probe_residue_at_coupled_block_edge"] - fixed_g_extension[0]["probe_residue"]) < 1e-12
    return {"rows": rows, "carrier_geometric_envelope": [envelope_lo, envelope_hi],
            "gain_carrier_geometric_envelope": [gain_lo, PROBE_COST],
            "fixed_g_B6_extension": fixed_g_extension,
            "direct_check": {"n_active_matrix": len(eigenvalues), "edge": float(eigenvalues[0]),
                             "edge_abs_error": abs(small_edge - eigenvalues[0]),
                             "probe_residue_abs_error": abs(small_weight - expectation)},
            "bright_signed_gain_example": {"N": 32, "B": 6, "B_ext": 80, "g": crossing_g,
                                            "carrier_band": gain_band, "pole": edge, "residue": weight}}


def uv_scan():
    rows = []
    for cutoff in (26, 40, 60, 80, 120, 160):
        wait_for_load()
        _, _, _, _, energy, vertex = pairs(32, cutoff)
        keep = energy > 6
        sep = energy[keep] - PROBE_COST
        weight = (G * vertex[keep])**2
        rows.append([cutoff, float(weight.sum()), float(np.sum(weight / sep)),
                     float(np.sum(weight / sep**2))])
    slopes = np.polyfit(np.log(np.array(rows)[:, 0]), np.log(np.array(rows)[:, 1:]), 1)[0]
    return {"columns": ["B_ext", "sum_W", "abs_Re_sigma", "lorentz_linear_slope"],
            "rows": rows, "log_log_slopes": slopes.tolist()}


def retained_example():
    energies = np.array([0, 3, 11/3])
    populations = np.exp(-2 * np.pi * energies)
    populations /= populations.sum()
    return {"costs": energies.tolist(), "beta_in_cost_units": 2 * math.pi,
            "line_frequency": 2/3, "positive_line_weight_divided_by_pi": float(populations[1] - populations[2])}


def headline(data):
    return {
        "scope_verdict": "SCOPE-CHANGED",
        "probe_pair_criterion": "GO_DEGENERATE for the signed window under the stated maps and budget separation",
        "interacting_criterion": "NOT_DECIDABLE",
        "recommendation": "HOLD the full derived-echo line on a matched and renormalized rotating-frame Lehmann response",
        "inject": False,
        "candidate_disposition": "Retire the probe-pair-only lossless wall; six uniform gain-screen failures",
        "scope_boundary": "The candidate gap proof uses a diagonal excluded block. In the bosonic lift its lower edge and probe residue depend on g and B_ext.",
        "T1": data["published"],
        "Q_c": data["kerr"]["Q_c"],
        "kerr": {event: {"log10_s": item["log10_s"],
                         "b": {channel: c["b"] for channel, c in item["channels"].items()}}
                 for event, item in data["kerr"]["events"].items()},
        "lift_G_0p08": [row for row in data["lift"]["rows"] if row["g"] == G],
        "bright_signed_gain_example": data["lift"]["bright_signed_gain_example"],
        "fixed_g_B6_extension": data["lift"]["fixed_g_B6_extension"],
        "uv": data["uv"],
        "retained_example": data["retained_example"],
    }


def write_json(path, obj):
    path.write_text(json.dumps(obj, allow_nan=False, sort_keys=True, indent=2) + "\n")


def main():
    wait_for_load()
    port = kerr()
    data = {"published": published_replay(), "pair_support": verify_pair_rules(),
            "kerr": port, "lift": lift_scan(port), "uv": uv_scan(),
            "retained_example": retained_example()}
    write_json(HERE / "audit_results.json", data)
    write_json(HERE / "wave19_handoff.json", headline(data))


if __name__ == "__main__":
    main()
