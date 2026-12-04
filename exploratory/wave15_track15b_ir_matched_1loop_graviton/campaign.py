"""Reproduce the finite-transfer matching and diamond diagnostics."""

import argparse
from functools import lru_cache
from itertools import islice
import json
from pathlib import Path

import numpy as np

from dispersion import moments, project_mhv
from grid import Grid, contact, heavy, local, setup
from interference import NAMES, dressing, partial_wave_map
from joint import solve
from spectral import SPECTRA

HERE = Path(__file__).resolve().parent
LAM, RESOLUTION = 0.02173661619638152, .01
DIAMONDS = (10, 20, 30, 40, 45, 60, 100, 150, 200, 300, 400, 500)
MODES = ("none", "soft", "cut_matched")


@lru_cache(maxsize=8)
def lower(r, reference):
    system = setup(Grid(1, r=r, q0=reference))
    q = system["p"]**2
    pole = local(system, 1/q, 0*q, 0*q, 0*q)
    source = pole + sum(moments(system, LAM, SPECTRA["SM"], RESOLUTION, 64).values())
    bare = np.stack([contact(system, name) for name in NAMES], axis=1)
    columns = {"none": bare}
    for mode in MODES[1:]:
        shift = [project_mhv(system, lambda s,t: dressing(name,s,t,LAM,RESOLUTION,mode), 64)
                 for name in NAMES]
        columns[mode] = bare + np.stack(shift, axis=1)
    return system, source, columns


def select(data, diamond):
    nn, psd, cn, cp, _, bn, bp = data
    cutoff = np.inf if diamond is None else diamond
    inc, ib = bn <= cutoff, bp <= cutoff
    return nn[inc], psd[ib], cn[inc]/LAM, cp[ib]/LAM


def check(data, reference, r, mode, diamond, bound=None, phase=True):
    _, source, columns = lower(r, reference)
    rays = select(data, diamond)
    wave = partial_wave_map(LAM)
    fit, x = solve(*rays, source, columns[mode], wave if bound else None, bound, phase)
    fit.update(reference=reference, mode=mode, diamond=diamond, partial_wave_cap=bound,
               scalar_count=len(rays[0]), block_count=len(rays[1]))
    if np.all(np.isfinite(x)):
        fit.update(wilson=dict(zip(NAMES, map(float, x[-len(NAMES):]))),
                   ordered_contact_pw_l2_at_one=float(np.linalg.norm(wave @ x[-len(NAMES):])))
    return fit, x


def run(factors, orders, quick, focused=None):
    for factor in factors:
        for r in orders:
            for ref in ((.0001,) if focused else (.0001,.0004)):
                if factor == 16 and r == 10 and ref == 0.0004:
                    continue
                rows = lower(r, ref)[0]
                data = heavy(Grid(factor, r, q0=ref), rows, return_impacts=True)
                settings = [(mode, None, None) for mode in MODES]
                settings += [(mode, None, .25) for mode in MODES[1:]]
                if ref == .0001:
                    cuts = DIAMONDS if not quick and factor in (1, 4, 8) else (40, 45, 500)
                    settings += [(mode, cut, None) for mode in MODES for cut in cuts]
                elif not quick:
                    settings += [(mode, cut, None) for mode in MODES for cut in (40, 45, 100)]
                if focused:
                    cuts = (None,) if focused == "phase" else (None,45)
                    settings = [(mode, cut, None) for mode in ("none","cut_matched")
                                for cut in cuts]
                for mode, diamond, bound in settings:
                    record, _ = check(data, ref, r, mode, diamond, bound,phase=focused!="equality")
                    record.update(refinement=factor, R=r)
                    print(factor, r, ref, mode, diamond, bound, record["status"],
                          record["phase"], f'{record["ordered_contact_pw_l2_at_one"]:.5g}',
                          flush=True)
                    yield record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--factor", type=int, nargs="+", default=[1, 4, 8, 16])
    parser.add_argument("--order", type=int, nargs="+", default=[8, 10])
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--focused", nargs="?", const="equality",choices=("equality","phase"),
                        help="baseline checks by direct equality or phase-I")
    parser.add_argument("--output", type=Path, default=HERE/"results.json")
    parser.add_argument("--limit",type=int,help="publish the first N completed phase diagnostics")
    args = parser.parse_args()
    task = run(args.factor, args.order, args.quick,args.focused)
    rows = task if args.limit is None else islice(task,args.limit)
    with args.output.open("w") as out:
        out.write("[\n")
        for i, row in enumerate(rows):
            if i:
                out.write(",\n")
            out.write(json.dumps(row, allow_nan=False))
            out.flush()
        out.write("\n]\n")


if __name__ == "__main__":
    main()
