"""Reproduce all serialized Wave 21B results with exact arithmetic."""

import argparse
from collections import Counter
import json
from math import gcd
from pathlib import Path

import sympy as s

from flux import IAChow, ia_ambient_constraints, ia_three_flux, product_flux
from geometry import (canonical_s6_transversality, canonical_singlets, canonical_splits,
                      check_class_curves, compact_base_examples, residuals)
from product_scan import sweep
from selection import anomalies, character, scan
from tops import classify, complementary_parent, parent_aliases, stack_height

HERE = Path(__file__).resolve().parent


def encode(value):
    if isinstance(value,dict):
        return {str(key):encode(v) for key,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [encode(v) for v in value]
    if isinstance(value,s.Integer):
        return int(value)
    if isinstance(value,s.Basic):
        return str(value)
    return value


def write(name,data):
    (HERE/name).write_text(json.dumps(encode(data),indent=2,allow_nan=False)+"\n")


def charges():
    models = classify()
    cases = {}
    for model,data in models.items():
        for row in data["embeddings"]:
            if not row["vertices"]:
                continue
            name = model+"/"+",".join(map(str,row["Y"]))
            table = character(model,row)
            selection = scan(table["loci"])
            for survivor in selection["survivors"]:
                survivor["light_MSSM_anomalies"] = anomalies(survivor)
            cases[name] = {**table,**selection}
    return models,cases


def route_summary(geom, cases):
    results = {}
    for name, case in cases.items():
        if not case["survivors"]:
            continue
        base = geom[name]
        first = case["survivors"][0]
        anomaly = first["light_MSSM_anomalies"]
        # These examples just solve the abstract mixed non-Abelian conditions.
        # The actual primitive gauge lattice and G4 pushforwards are separate tests.
        if anomaly["SU2_sq_q"] == 0:
            k = (1,1,-3)
        else:
            k = (3,0,-3)
        stack_pairings = [sum(x*y for x,y in zip(k,base[w])) for w in ("W2","W3")]
        assert stack_pairings == [anomaly["SU2_sq_q"],anomaly["SU3_sq_q"]]
        model,ys = name.split("/",1)
        y1,y2 = map(s.Rational,ys.split(","))
        t2,t3 = stack_height(model[:-1]),stack_height(model[-1])
        K,al,be,W2,W3 = (s.Matrix(base[key]) for key in ("K","alpha","beta","W2","W3"))
        heights11 = 2*K+t2[0]*W2+t3[0]*W3
        heights12 = K-al+be+t2[1]*W2+t3[1]*W3
        heights22 = 4*K-2*al+t2[2]*W2+t3[2]*W3
        bYY = y1*y1*heights11+2*y1*y2*heights12+y2*y2*heights22
        bYq = y1*heights11+y2*heights12  # all surviving complements use q'=omega1
        eq = s.Matrix.vstack(W2.T,W3.T,bYY.T,(2*bYq).T)
        target = s.Matrix([anomaly[key] for key in ("SU2_sq_q","SU3_sq_q","Y_sq_q","Y_q_sq")])
        # The light MSSM hypercharged index profile is assumed at the parent-geometry level.
        # Neutral singlets cannot alter these four rows. Other hypercharged parent chirality can.
        necessary = {"rows":eq.tolist(),"target":list(target),"rank":eq.rank(),
                     "augmented_rank":eq.row_join(target).rank(),
                     "dual_separators":[list(v) for v in eq.T.nullspace() if (v.T*target)[0]]}
        if necessary["rank"] == necessary["augmented_rank"]:
            sol = eq.gauss_jordan_solve(target)[0]
            necessary["solution"] = list(sol)
        results[name] = {"mixed_anomalies":anomaly,"abstract_nonabelian_only_k":k,"gcd":gcd(*k),
                         "abstract_stack_pairings":stack_pairings,"VEVs":[],
                         "parent_MSSM_mixed_GS_test":necessary}
    return results


def evidence(run_sweep):
    model,cases = charges()
    example = compact_base_examples()
    support = {key:check_class_curves(key.split("/",1)[0],key,base,cases[key]["survivors"][0]["assignment"])
               for key,base in example.items()}
    compact = {"base_multidegrees":example, "curve_J_degrees":support,
               "gauging_necessity":route_summary(example,cases)}
    if run_sweep:
        scans = list(sweep())
        write("product_sweep.json",scans)
    else:
        scans = json.loads((HERE/"product_sweep.json").read_text())
    P3 = IAChow(3,2,0)
    return {
        "tops":model,"parents":parent_aliases(),"C05_inherited":complementary_parent(),
        "canonical_C04":{"splits":canonical_splits(),"singlets":canonical_singlets(),
                         "singlet_6_transversality":canonical_s6_transversality()},
        "residual_nonabelian_equations":{top:residuals(top) for top in model},
        "selection":cases, "compact_effectivity":compact,
        "P3_IxA":{"three_source_subspace":ia_three_flux(P3),
                   "ambient_pairings":ia_ambient_constraints(P3)},
        "product_IxA":{"marked_example":product_flux(),
                       "sweep_rows":len(scans),
                       "integral_witnesses":sum(row["integer_image_contains_partial_target"] for row in scans),
                       "rational_inconsistent":sum(row["matrix_rank"]!=row["augmented_rank"] for row in scans)},
    }


def handoff(data):
    cases = data["selection"]
    by_mechanism = Counter()
    counts = Counter()
    for case in cases.values():
        counts.update(case["selection_cases"])
        by_mechanism.update(x["mechanism"] for x in case["survivors"])
    survivors = [row for case in cases.values() for row in case["survivors"]]
    flux = data["P3_IxA"]["ambient_pairings"]
    sweep_result = data["product_IxA"]
    return {
        "verdict":"OPEN","recommendation":"HOLD",
        "top_orbits":len(data["tops"]),
        "finite_hypercharge_embeddings":sum(len(row["embeddings"]) for row in data["tops"].values()),
        "tree_equality_faces":len(cases),
        "assignments":sum(x["assignments"] for x in cases.values()),
        "selection_cases":dict(counts),
        "C04_assignments":cases["IA/1,0"]["assignments"],
        "C04_survivors":len(cases["IA/1,0"]["survivors"]),
        "surviving_embeddings":[name for name,row in cases.items() if row["survivors"]],
        "selection_survivors":dict(by_mechanism),
        "surviving_rows_with_distinct_Higgs_curves":sum(
            row["assignment"]["Hu"][0].rstrip("*") != row["assignment"]["Hd"][0].rstrip("*")
            for row in survivors),
        "P3_Q_gcd":gcd(*map(int,flux["rows"]["Q"])),
        "P3_rational_rank":flux["matrix_rank"],"P3_augmented_rank":flux["augmented_rank"],
        "product_rows":sweep_result["sweep_rows"],
        "product_rational_inconsistent":sweep_result["rational_inconsistent"],
        "product_integral_witnesses":sweep_result["integral_witnesses"],
        "class_integral_flux_witnesses":0,
        "scope":"Generic minimal F5 top orbits at tree equality. Ambient product flux exclusions are marked-base tests.",
        "next_gap":"Integral matter-surface and divisor-product flux lattice for the surviving equality embeddings, or a new integral class with all three-family pairings.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-sweep",action="store_true",help="reuse the independently serialized bounded product sweep")
    args = parser.parse_args()
    data = evidence(not args.reuse_sweep)
    write("evidence.json",data)
    write("handoff.json",handoff(data))
    print(json.dumps(encode(handoff(data)),indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
