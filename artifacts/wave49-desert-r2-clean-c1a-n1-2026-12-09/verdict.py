"""Frozen reducer for raw measurements, with fail-closed milestone gates."""
from itertools import product
import json
import math
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())["inputs"]


def finite(value):
    return type(value) in (float, int) and math.isfinite(value)


def agrees(x, y, tolerance):
    return finite(x) and finite(y) and abs(x - y) <= tolerance * max(abs(x), abs(y), 1e-300)


def keyed(rows, keys, expected):
    unique = {tuple(row[k] for k in keys): row for row in rows}
    return unique if len(unique) == len(rows) and unique.keys() == expected else {}


def flow_pass(row):
    fields = ("mu", "proton_floor", "ceiling", "mismatch", "lambda_min", "max_q", "end_scale", "planck")
    return (
        all(finite(row.get(k)) for k in fields)
        and max(DESIGN["fixed_proton_floor_GeV"], row["proton_floor"]) <= row["mu"] <= row["ceiling"]
        and 0 <= row["mismatch"] <= DESIGN["unification_relative_tolerance"]
        and row["lambda_min"] >= 0 and 0 <= row["max_q"] < 4 * math.pi
        and agrees(row["end_scale"], row["planck"], 1e-9)
    )


def coverage(records, required):
    covered = set()
    for row in records:
        reference = row.get("reference_coefficients", [])
        measured = row.get("measured_coefficients", [])
        if (type(row.get("operators_expected")) is list and row["operators_expected"]
                and sorted(row["operators_expected"]) == sorted(row.get("operators_implemented", []))
                and len(reference) == len(measured) == len(row["operators_expected"])
                and any(finite(x) and x != 0 for x in reference)
                and all(agrees(x, y, 1e-9) for x, y in zip(reference, measured))):
            covered.add(row["sector"])
    return sorted(set(required) - covered)


def evaluate(results):
    axes = DESIGN["offset_axis"]
    scales = DESIGN["axion_scales_GeV"]
    expected = set(product(scales, axes, axes, axes))
    box = keyed(results.get("box", []), ("fa", "top", "alpha", "higgs"), expected)
    counts = {}
    for fa in scales:
        rows = [row for key, row in box.items() if key[0] == fa]
        inner = [row for row in rows if max(abs(row[k]) for k in ("top", "alpha", "higgs")) <= 2]
        counts[str(fa)] = {"inner": sum(map(flow_pass, inner)), "outer": sum(map(flow_pass, rows))}
    required_bbn = DESIGN["bbn_y_range"]
    decay = results.get("decay", [])
    scanned = {
        row["fa"] for row in decay
        if row["y"] == required_bbn[0] or row["y"] == required_bbn[1]
    }
    bbn = (
        scanned == set(scales)
        and all(any(row["fa"] == fa and row["y"] == edge for row in decay)
                for fa in scales for edge in required_bbn)
        and all(any(flow_pass(row) and finite(row.get("lifetime_s"))
                    and 0 < row["lifetime_s"] < DESIGN["bbn_max_s"]
                    and required_bbn[0] <= row["y"] <= required_bbn[1]
                    for row in decay if row["fa"] == fa) for fa in scales)
    )
    pq = keyed(results.get("pq", []), ("fa",), {(fa,) for fa in scales})
    pq_pass = bool(pq) and all(
        abs(row["color_anomaly"]) == 1 and row["extra_colored_fields"] == 0
        and row["pq_decay_charge"] == 0
        and finite(row["pq_yukawa"]) and 0 < row["pq_yukawa"] ** 2 < 4 * math.pi
        for row in pq.values()
    )
    missing_rge = coverage(results.get("rge_checks", []), DESIGN["required_two_loop_sectors"])
    d1_benchmark = bool(box) and bbn and pq_pass and all(c["inner"] == 125 for c in counts.values())

    solutions = keyed(results.get("boltzmann_anchors", []), ("solver",), {("Radau",), ("LSODA",)})
    cp_min, cp_max = DESIGN["cp_bounds"]
    boltz_ok = bool(solutions) and all(
        agrees(row["eta_B"], DESIGN["eta_B_target"], DESIGN["eta_B_relative_tolerance"])
        and 0 <= row["delta_neff"] <= DESIGN["delta_neff_max"]
        and cp_min <= row["sin_delta"] <= cp_max
        for row in solutions.values()
    )
    if boltz_ok:
        boltz_ok = (
            solutions[("Radau",)]["sin_delta"] == solutions[("LSODA",)]["sin_delta"]
            and agrees(solutions[("Radau",)]["delta_neff"], solutions[("LSODA",)]["delta_neff"],
                       DESIGN["solver_relative_tolerance"])
        )
    axis = range(DESIGN["corridor_axis_points"])
    corridor = keyed(results.get("corridor", []), ("i", "j"), set(product(axis, axis)))
    viable = sum(
        finite(row["eta_per_phase"]) and row["eta_per_phase"] > 0
        and cp_min <= DESIGN["eta_B_target"] / row["eta_per_phase"] <= cp_max
        and finite(row["delta_neff"]) and 0 <= row["delta_neff"] <= DESIGN["delta_neff_max"]
        for row in corridor.values()
    )
    d2 = boltz_ok and bool(corridor) and viable > 0

    rungs = DESIGN["eft_uv_rungs"] + DESIGN["eft_sequential_rungs"]
    expected_eft = set(product(scales, rungs, DESIGN["eft_mechanisms"]))
    scores = keyed(results.get("eft", []), ("fa", "rung", "mechanism"), expected_eft)
    eft_pass = bool(scores) and all(
        row["dimensionless_status"] == row["physical_status"] == DESIGN["eft_status"]
        and row["chh"] == row["cR2"] == 0
        and row["scale"] > 0 and all(mass > row["scale"] for mass in row["integrated_masses"])
        and row["dimensionless_margin"] >= 0
        and agrees(row["dimensionless_margin"], row["physical_margin"], DESIGN["eft_relative_tolerance"])
        for row in scores.values()
    )
    expected_controls = set(product(DESIGN["eft_control_names"], ("dimensionless_M", "physical_GeV")))
    controls = keyed(results.get("eft_controls", []), ("name", "convention"), expected_controls)
    control_pass = bool(controls) and all(
        row["status"] == {"g3": "EXCLUDED", "coupled": "EXCLUDED", "locked_pole": "UNRESOLVED",
                          "missing": "UNRESOLVED"}[row["name"]]
        and (row["name"] != "coupled" or row["active_family"] == "coupled")
        for row in controls.values()
    )
    missing_eft = coverage(results.get("matching_checks", []), DESIGN["required_matching_channels"])
    d3_benchmark = eft_pass and control_pass
    full = d1_benchmark and d2 and d3_benchmark and not missing_rge and not missing_eft
    partial = d1_benchmark or d2 or d3_benchmark
    return {
        "verdict": ("C1A_N1_PERTURBATIVE_DESERT_PASS" if full else
                    "PARTIAL_C1A_N1_DESERT" if partial else "C1A_N1_DESERT_NOT_ESTABLISHED"),
        "counts": counts, "bbn_corridor_exists": bbn, "pq_charge_and_yukawa": pq_pass,
        "d1_benchmark": d1_benchmark, "d2": d2, "viable_corridor_rows": viable,
        "d3_benchmark": d3_benchmark, "eft_controls": control_pass,
        "missing_two_loop_sectors": missing_rge, "missing_matching_channels": missing_eft,
    }


if __name__ == "__main__":
    import sys
    with open(sys.argv[1]) as source:
        print(json.dumps(evaluate(json.load(source)), indent=2, allow_nan=False))
