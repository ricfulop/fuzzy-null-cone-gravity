"""Sensitivity to independent local running directions of the four contacts."""

import json

import numpy as np

from campaign import HERE, lower, select
from dispersion import project_mhv
from grid import Grid, heavy
from interference import NAMES, local_running
from joint import solve


def main():
    records = []
    system, b, variants = lower(8,.0001)
    shifts = np.column_stack([project_mhv(system,lambda s,t: local_running(k,s,t),64)
                             for k in NAMES])
    mat = np.column_stack((variants["cut_matched"],shifts))
    for refinement in (1,8):
        data = heavy(Grid(refinement), system,return_impacts=True)
        result, _ = solve(*select(data,None),b,mat)
        records.append(dict(refinement=refinement, R=8, q0=.0001, independent_running_contacts=4,
                            **result))
        print(records[-1],flush=True)
    (HERE/"counterterms.json").write_text(json.dumps(records,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
