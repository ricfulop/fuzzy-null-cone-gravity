"""Grid validation and reproducible finite-window exponents."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from harvest import write
from sweep import GATE
from verdict import classify

ROOT = Path(__file__).resolve().parent


def lookup(data, axes, key):
    rows = {tuple(row[name] for name in axes):row for row in data}
    if set(rows)!=set(key) or len(rows)!=len(data):
        raise ValueError(f"incomplete or duplicate grid {axes}")
    return rows


def fit(samples, floor=1e-12):
    used = [(x,y) for x,y in samples if y is not None and y>floor]
    if len(used)<2:
        return None
    used = used[-4:]
    x,y = np.log(np.array(used).T)
    local = np.diff(y)/np.diff(x)
    return {"slope":float(np.polyfit(x,y,1)[0]),
            "points":[x for x,_ in used],"secant_range":[float(min(local)),float(max(local))]}


def calculate(sweep, supplement):
    areas,depths,profiles = (GATE[k] for k in ("areas","shell_depths","profiles"))
    axes = ("area","depth","profile")
    grid = list(product(areas,depths,profiles))
    rows = lookup(sweep["rows"],axes,grid)
    extra = lookup(supplement["rows"],axes,grid)
    spectra = lookup(sweep["spectral"],("particle","depth","profile"),product("gf",depths,profiles))
    m = sweep["matter"]
    matter = lookup(m["rows"],("area","word"),product(areas,GATE["matter_words"]))
    result = {"algebra":{},"exchange":{},"spectral":{},"matter":{}}

    def exponent_grid(read):
        return {
            "area_at_fixed_depth":{
                f"{p}/{d}":fit([(a,read(a,d,p)) for a in areas]) for p,d in product(profiles,depths)},
            "depth_at_fixed_area":{
                f"{p}/{a}":fit([(d,read(a,d,p)) for d in depths]) for p,a in product(profiles,areas)},
        }

    for name,kind,metric in product("gf",("cross","boost"),
            ("fixed_input","interior_inputs","edge_outputs","edge_from_interior","interior_outputs","full")):
        result["algebra"][f"{name}/{kind}/{metric}"] = exponent_grid(
            lambda a,d,p:rows[a,d,p]["algebra"][name][kind][metric]
        )
    for word in GATE["exchange_words"]:
        metrics = ("fixed_gram_column","edge_block_lower_bound") if len(word)==2 else ("edge_block_lower_bound",)
        for metric in metrics:
            result["exchange"][f"{word}/{metric}"] = exponent_grid(
                lambda a,d,p:rows[a,d,p]["exchange"][word][metric]
            )
        extras = ("full_gram","lowest_type_gram","growing_interior_gram") if len(word)==2 else (
            "lowest_type_seed_gram","edge_seed_gram")
        for metric in extras:
            result["exchange"][f"{word}/{metric}"] = exponent_grid(
                lambda a,d,p:extra[a,d,p]["exchange"][word].get(metric)
            )
    for name,profile in product("gf",profiles):
        result["spectral"][f"{name}/{profile}"] = fit(
            [(d,spectra[name,d,profile]["resolvent_error"]) for d in depths]
        )
    for word in GATE["matter_words"]:
        result["matter"][word] = fit([(a,matter[a,word]["boost_correction"]) for a in areas])
    terminal = rows[areas[-1],depths[-1],"sharp"]
    evidence = {
        "schema_version":1,
        "metrics":{
            "classical_edge_identity":max(v["edge_identity_residual"]
                for b in sweep["classical"].values() for v in b.values()),
            "terminal_commutator":max(x[k]["fixed_input"] for x in terminal["algebra"].values()
                                     for k in ("cross","boost")),
            "terminal_exchange":max(terminal["exchange"][w]["fixed_gram_column"]
                                   for w in ("gg","gf","ff")),
            "terminal_resolvent_error":max(spectra[n,depths[-1],"sharp"]["resolvent_error"] for n in "gf"),
            "finite_counterexample":sweep["classical"][str(depths[0])]["g"]["cross_top_diagonal"],
            "matter_slope":result["matter"]["gg"]["slope"],
        },
        "flags":{
            "complete_finite_grid":True,
            "exact_matter_trace_checks":all(v==0 for v in m["anomaly_operator_residual"].values())
                and m["gauss_violations"]==m["hermiticity_integer_max"]==0
                and m["removed_singlet_negative_control"]["gravity_y"]==-6,
            "joint_limit_certificate":False,
            "principal_measure_identified":False,
            "microscopic_stress_derivation":False,
            "exact_limit_obstruction":False,
        },
    }
    return {"evidence":evidence,"verdict":classify(evidence),"finite_window_fits":result}


def load(name):
    return json.loads((ROOT/"results"/name).read_text())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    result = calculate(load("sweep.json"),load("supplement.json"))
    if args.write:
        write(ROOT/"results"/"summary.json",result)
    else:
        print(result["verdict"])
