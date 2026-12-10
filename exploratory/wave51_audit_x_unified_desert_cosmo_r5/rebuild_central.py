"""Independently repeat the central coupled, spurion and inflation calculations."""
import argparse
from math import isclose, log, sqrt

import numpy as np

from coupled_flow import MP, record_state, shoot
from covariant_modes import evaluate as solve_modes
from probe_a import HERE, RESULTS, read, write
from spurion_flow import evaluate as solve_spurions


def rebuild(card):
    central, flow = shoot(card,tol=8e-10,knots=96)
    scales = (card["M_S"],card["M_Phi1"],central["M_D"],card["M_Phi2"],central["M_Q"],
              sqrt(2*card["lambda_PQ"])*card["f_a"])
    grid = [*map(float,np.linspace(log(1e11),log(MP),240)),*map(log,scales)]
    trajectory = [{"ln_mu":t,**record_state(flow,t)} for t in grid]
    spurions = solve_spurions(card,central)
    modes = solve_modes(card,trajectory)
    return {"coupled_central":{"row":central,"trajectory":trajectory},
            "covariant_inflation":modes,"spurion_flow":spurions}


def validate(data, archived):
    def agreement(new, old, keys):
        for k in keys:
            if not isclose(new[k],old[k],rel_tol=1e-5,abs_tol=1e-14):
                raise ValueError(f"Fresh central benchmark differs at {k}: {new[k]} / {old[k]}")

    running = ("M_D","M_Q","M_U","min_lambda_H","max_yukawa_squared","min_unit_sphere_V4_lower_bound")
    agreement(data["coupled_central"]["row"],archived["coupled_central"]["row"],running)
    new, old = data["spurion_flow"],archived["spurion_flow"]
    agreement(new["coupled_row"],old["coupled_row"],running)
    for key,value in new["spurion_probes"].items():
        nearest = min(old["spurion_probes"],key=lambda x:abs(log(float(x)/float(key))))
        agreement(value,old["spurion_probes"][nearest],("lH3B","mHB_GeV2"))
    for group,new in data["covariant_inflation"].items():
        agreement(new,archived["covariant_inflation"][group],("n_s","r","A_s","H_star_GeV","cutoff_vacuum_GeV"))
        if not 0 <= new["beta_iso"] < 1e-18:
            raise ValueError(f"Isocurvature suppression failed in {group}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write",action="store_true",help="replace the three central benchmark records")
    args = parser.parse_args()
    records = rebuild(read(HERE/"input_parameters.json"))
    if args.write:
        for name, result in records.items():
            write(RESULTS/f"{name}.json",result)
    else:
        validate(records,{name:read(RESULTS/f"{name}.json") for name in records})
    print("Central coupled, spurion and inflation calculations finished")
