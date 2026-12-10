"""Frozen Wave 50 reducer for numerical evidence from a single model.

Absent calculations may be recorded as null. A model or schema mismatch
invalidates the submission. A grid counterexample only certifies an
obstruction when it comes from the requested complete two-loop system.
"""
from itertools import product
import json
from math import isfinite
from pathlib import Path
import re

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
FULL, PARTIAL, OBSTRUCTED, INVALID = GATE["verdicts"]


def number(value):
    return type(value) in (float, int) and isfinite(value)


def eq(value, target):
    return number(value) and value == target


def between(value, low, high):
    return number(value) and low <= value <= high


def grid(rows, extent, species):
    expected = set(product(range(-extent, extent + 1), repeat=3))
    seen = {tuple(row["offsets"]) for row in rows}
    if len(rows) != len(expected) or seen != expected:
        raise ValueError("incomplete or duplicate grid")
    return sum(
        all(number(row[key]) for key in ("M_U", "min_lambda_H", "max_alpha", "max_abs_lambda"))
        and GATE["MU_floor_GeV"] < row["M_U"] < species
        and row["min_lambda_H"] > 0
        and 0 <= row["max_alpha"] < GATE["perturbative_limit"]
        and 0 <= row["max_abs_lambda"] < GATE["perturbative_limit"]
        for row in rows
    )


def relative(a, b, target):
    return all(number(x) for x in (a, b)) and max(abs(a - b), abs(a - target)) < (
        target * GATE["relative_kinetic_tolerance"]
    )


def reduce(evidence):
    try:
        return _reduce(evidence)
    except (TypeError, ValueError, KeyError, OverflowError, AttributeError):
        return {"verdict": INVALID}


def _reduce(evidence):
    if evidence["schema"] != GATE["schema"] or evidence["model"] != GATE["model"]:
        raise ValueError("wrong schema or model")
    model_hash = evidence["parameter_sha256"]
    if not re.fullmatch("[0-9a-f]{64}", model_hash):
        raise ValueError("invalid model fingerprint")
    blocks = [evidence[k] for k in ("rge", "cosmology", "kinetics", "eft")]
    if any(block["parameter_sha256"] != model_hash for block in blocks):
        raise ValueError("cross-model evidence")
    rge, cosmo, kinetic, eft = blocks
    species = rge["Lambda_sp"]
    if not number(species) or species <= GATE["MU_floor_GeV"]:
        raise ValueError("invalid species ceiling")
    counts = {n: grid(rge["grids"][str(n)], n, species) for n in (2, 3)}
    loops = rge["beta_orders"]
    full_running = set(loops) == set(GATE["required_two_loop_sectors"]) and all(
        eq(order, 2) for order in loops.values()
    ) and isinstance(rge["two_loop_coverage_sha256"], str) and re.fullmatch(
        "[0-9a-f]{64}", rge["two_loop_coverage_sha256"]
    ) is not None
    spectrum = (
        all(eq(rge[key], GATE[key]) for key in ("W", "gstar_UV", "supertrace_UV", "fa_GeV", "N_DW"))
        and rge["PQ"] == GATE["PQ"] and rge["E_over_N"] == GATE["E_over_N"]
        and eq(rge["additional_colored_multiplets"], 0)
    )
    axion = cosmo["axion"]
    relic = (
        eq(axion["angle_min"], 0) and eq(axion["angle_max"], GATE["perturbative_limit"] / 4)
        and between(axion["Omega_h2"], 0.1176, 0.1224)
        and axion["scan"][0]["fa_GeV"] <= 1e11
        and axion["scan"][-1]["fa_GeV"] >= 2.5e11
        and len(axion["scan"]) >= 3
    )
    decay = rge["decay"]
    vl_decay = (
        all(number(decay[key]) for key in ("y_lo", "y_hi", "margin_lo", "margin_hi", "tau_max_s", "fcnc_ratio"))
        and 0 < decay["y_lo"] < decay["y_hi"] <= decay["y_lo"] + 1e-5
        and decay["margin_lo"] > 0 >= decay["margin_hi"]
        and 0 < decay["tau_max_s"] < 0.1 and 0 <= decay["fcnc_ratio"] < 1
    )
    u1 = full_running and counts == {2: 125, 3: 343} and spectrum and relic and vl_decay

    wall = cosmo["wall"]
    wall_keys = ("Delta_V", "T_ann", "T_dom", "tau_S", "pta_ratio_max", "cmb_ratio")
    wall_safe = (
        all(number(wall[k]) for k in wall_keys)
        and wall["Delta_V"] > 0 and wall["T_ann"] > max(0.1, wall["T_dom"])
        and 0 < wall["tau_S"] < 1e-3
        and 0 <= wall["pta_ratio_max"] < 1 and 0 <= wall["cmb_ratio"] < 1
    )
    inf = cosmo["inflation"]
    inflation_window = (
        eq(inf["N_star"], GATE["inflation_N"])
        and between(inf["ns"], *GATE["ns_range"])
        and number(inf["r"]) and 0 <= inf["r"] < GATE["r_max"]
        and number(inf["As"]) and abs(inf["As"] - GATE["As_target"]) <= GATE["As_2sigma"]
        and between(inf["beta_iso"], 0, GATE["inflation_beta_iso_max"])
        and number(inf["Lambda_uni"]) and number(rge["M_U"])
        and inf["Lambda_uni"] > max(species, rge["M_U"])
    )
    u2 = full_running and counts[2] == 125 and wall_safe and inflation_window

    radau = kinetic["Radau"]
    lsoda = kinetic["LSODA"]
    u3 = (
        isinstance(rge["phi1_state_sha256"], str)
        and re.fullmatch("[0-9a-f]{64}", rge["phi1_state_sha256"]) is not None
        and kinetic["phi1_state_sha256"] == rge["phi1_state_sha256"]
        and relative(radau["eta_B"], lsoda["eta_B"], GATE["eta_B"])
        and between(radau["Delta_N_eff"], *GATE["Neff_range"])
        and relative(radau["Delta_N_eff"], lsoda["Delta_N_eff"], radau["Delta_N_eff"])
        and radau["Delta_N_eff"] <= GATE["Neff_max"]
        and between(kinetic["sin_delta"], -1, 1)
        and kinetic["symmetry"] == "Z3_lep" and eq(kinetic["m_beta_beta"], 0)
    )
    channels = eft["matching"]
    if set(channels) != set(GATE["wilson_channels"]):
        raise ValueError("wrong Wilson schema")
    derived = all(isinstance(row, dict) and number(row["shift"]) and row["source"]
                  and row["mass_terms"] for row in channels.values())
    scores = eft["live_scores"]
    expected_scores = set(product(GATE["rungs"], GATE["wilson_bases"], GATE["units"]))
    pairs = {(row["rung"], row["baseline"], row["unit"]): row for row in scores}
    if len(pairs) != len(scores) or not set(pairs) <= expected_scores:
        raise ValueError("duplicate or unexpected score")
    controls = {(row["control"], row["unit"]): row["status"] for row in eft["controls"]}
    expected_controls = {(k, unit): v for k, v in GATE["controls"].items() for unit in GATE["units"]}
    live = (
        eft["bounds_sha256"] == GATE["amd_bounds_sha256"]
        and set(pairs) == expected_scores and controls == expected_controls
        and all(row["status"] == "ADMISSIBLE" and number(row["coupled_margin"])
                and row["coupled_margin"] >= 0 for row in scores)
        and all(abs(pairs[rung, base, GATE["units"][0]]["coupled_margin"]
                    - pairs[rung, base, GATE["units"][1]]["coupled_margin"]) < 1e-7
                for rung, base in product(GATE["rungs"], GATE["wilson_bases"]))
    )
    u4 = derived and live and eq(eft["c_hh"], 0) and eq(eft["c_R2"], 0)

    pillars = {"U1": bool(u1), "U2": bool(u2), "U3": bool(u3), "U4": bool(u4)}
    if all(pillars.values()):
        verdict = FULL
    elif full_running and counts != {2: 125, 3: 343}:
        verdict = OBSTRUCTED
    else:
        verdict = PARTIAL
    return {"verdict": verdict, "pillars": pillars, "box_pass_counts": counts,
            "diagnostics": {"full_running": full_running, "spectrum": spectrum,
                            "relic": relic, "VL_decay": vl_decay, "wall": wall_safe,
                            "inflation": inflation_window, "live_EFT": live}}
