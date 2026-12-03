"""Probe 4 (decisive): feasibility map in the (q0, E/M) plane on the audit's own rebuild.

Main map: q0 in {1, 1.5, 2, 3, 4, 8} x 1e-4, E/M in {0.005, 0.01, 0.02}, p_min = 0.01
(<= sqrt(q0) everywhere), R = 8, refinements 4x and 8x, modes cut_matched and none.
Scan: restricted exact-Farkas boundary on a finer (q0, E) lattice at 4x and 8x.
Control: p_min = 0.005 at E = 0.01 to separate the smearing edge from the reference.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

import ircore as ic
import pipeline as pl

HERE = Path(__file__).resolve().parent
Q0S = (1e-4, 1.5e-4, 2e-4, 3e-4, 4e-4, 8e-4)
ES = (0.005, 0.01, 0.02)


def main_map():
    out = []
    for factor in (4, 8):
        for E in ES:
            for q0 in Q0S:
                t0 = time.time()
                B = ic.build(r=8, q0=q0, E=E, factor=factor)
                for mode in ("cut_matched", "none"):
                    _, rec = pl.verdict(B, mode)
                    rec.update(R=8, refinement=factor, q0=q0, E=E, p_min=0.01, mode=mode,
                               log_q0_over_E2=float(np.log(q0 / E ** 2)), seconds=round(time.time() - t0, 1))
                    out.append(rec)
                    print(factor, E, q0, mode, rec["verdict"], rec["farkas"].get("exact_deficit"),
                          rec.get("phase1", {}).get("phase"), flush=True)
    return out


def boundary_scan():
    q0s = np.round(np.geomspace(1e-4, 1.6e-3, 17), 8)
    Es = (0.005, 0.00707, 0.01, 0.01414, 0.02, 0.0283)
    out = []
    for factor in (4, 8):
        for E in Es:
            for q0 in q0s:
                if q0 < 0.01 ** 2 - 1e-15:
                    continue
                B = ic.build(r=8, q0=float(q0), E=E, factor=factor, modes=("cut_matched", "none"))
                for mode in ("cut_matched", "none"):
                    _, far = pl.farkas(B, mode)
                    out.append(dict(refinement=factor, E=E, q0=float(q0), mode=mode,
                                    exact_deficit=far.get("exact_deficit"),
                                    log_q0_over_E2=float(np.log(q0 / E ** 2))))
                print(factor, E, q0, [o["exact_deficit"] for o in out[-2:]], flush=True)
    return out


def pmin_control():
    out = []
    for p_min in (0.005, 0.01):
        for q0 in (1e-4, 2e-4, 4e-4):
            B = ic.build(r=8, q0=q0, E=0.01, p_min=p_min, factor=8)
            _, rec = pl.verdict(B, "cut_matched", do_phase=False)
            rec.update(q0=q0, E=0.01, p_min=p_min, refinement=8, mode="cut_matched")
            out.append(rec)
            print("pmin", p_min, q0, rec["verdict"], rec["farkas"].get("exact_deficit"), flush=True)
    return out


def r10_spot():
    out = []
    for E in ES:
        for q0 in (1e-4, 2e-4, 4e-4):
            B = ic.build(r=10, q0=q0, E=E, factor=8)
            _, rec = pl.verdict(B, "cut_matched", do_phase=False)
            rec.update(R=10, q0=q0, E=E, refinement=8, mode="cut_matched")
            out.append(rec)
            print("R10", E, q0, rec["verdict"], rec["farkas"].get("exact_deficit"), flush=True)
    return out


def e_scan():
    """Fixed reference, IR resolution varied from deep in the hard regime (E << p_min) to E = p_min."""
    out = []
    for q0 in (1e-4, 2e-4, 4e-4):
        for E in (0.001, 0.002, 0.003, 0.005, 0.007, 0.0085, 0.01, 0.012):
            B = ic.build(r=8, q0=q0, E=E, factor=8)
            for mode in ("cut_matched", "none"):
                _, rec = pl.verdict(B, mode, do_phase=False)
                rec.update(R=8, refinement=8, q0=q0, E=E, p_min=0.01, mode=mode,
                           log_q0_over_E2=float(np.log(q0 / E ** 2)))
                out.append(rec)
                print("escan", q0, E, mode, rec["verdict"], rec["farkas"].get("exact_deficit"), flush=True)
    return out


def complete_map(regime, factor, jmax=600, cut=100):
    """The (q0, E) map on complete-spin systems: every J <= jmax at each mass node.
    regime 'U': uncut. regime 'D': causal-diamond projection b = 2J/sqrt(x) <= cut (Paper II truncation)."""
    out = []
    for E in ES:
        for q0 in Q0S:
            t0 = time.time()
            B = ic.build(r=8, q0=q0, E=E, factor=factor, spins=ic.complete_spins(jmax),
                         cut=cut if regime == "D" else None)
            for mode in (("cut_matched", "none") if regime == "D" else ("cut_matched",)):
                _, rec = pl.verdict(B, mode, do_phase=False)
                far, chk = rec["farkas"], rec.get("witness", {}).get("check", {})
                row = dict(regime=regime, b_D=cut if regime == "D" else None, jmax=jmax, R=8, refinement=factor,
                           q0=q0, E=E, p_min=0.01, mode=mode, log_q0_over_E2=float(np.log(q0 / E ** 2)),
                           verdict=rec["verdict"], farkas_deficit=far.get("exact_deficit"),
                           robust_deficit=far.get("robust_deficit"), worst_ray=far.get("worst_ray"),
                           witness_wave_norm=chk.get("wave_norm"), witness_wilson=chk.get("wilson"),
                           solve_status=rec.get("witness", {}).get("solve", {}).get("status"),
                           seconds=round(time.time() - t0, 1))
                if rec["verdict"] == "UNRESOLVED" or (rec["verdict"] not in ("INFEASIBLE_EXACT_FARKAS", "FEASIBLE_EXACT_WITNESS")):
                    ph = pl.phase1(B, mode)
                    row["phase1"] = ph.get("phase")
                    d = ph.get("phase")
                    row["verdict"] = ("FEASIBLE_PHASE1" if d is not None and d <= 1e-6 else
                                      "INFEASIBLE_PHASE1" if d is not None and d >= 1e-4 else "UNRESOLVED")
                out.append(row)
                print(regime, factor, E, q0, mode, row["verdict"], row["farkas_deficit"], row["witness_wave_norm"],
                      flush=True)
    return out


def pmin_map(factor=4, jmax=600, cut=100):
    """Separate E/p_min from q0/E^2: smearing floor p_min = 0.005 on the diamond complete-spin system."""
    out = []
    for E in (0.005, 0.01):
        for q0 in (2.5e-5, 5e-5, 1e-4, 2e-4, 4e-4):
            B = ic.build(r=8, q0=q0, E=E, p_min=0.005, factor=factor, spins=ic.complete_spins(jmax), cut=cut)
            _, rec = pl.verdict(B, "cut_matched", do_phase=False)
            far, chk = rec["farkas"], rec.get("witness", {}).get("check", {})
            row = dict(regime="D", b_D=cut, jmax=jmax, R=8, refinement=factor, q0=q0, E=E, p_min=0.005,
                       mode="cut_matched", q0_over_E2=q0 / E ** 2, q0_over_pmin2=q0 / 0.005 ** 2,
                       verdict=rec["verdict"], farkas_deficit=far.get("exact_deficit"),
                       witness_wave_norm=chk.get("wave_norm"))
            if rec["verdict"] not in ("INFEASIBLE_EXACT_FARKAS", "FEASIBLE_EXACT_WITNESS"):
                d = pl.phase1(B, "cut_matched").get("phase")
                row["phase1"] = d
                row["verdict"] = ("FEASIBLE_PHASE1" if d is not None and d <= 1e-6 else
                                  "INFEASIBLE_PHASE1" if d is not None and d >= 1e-4 else "UNRESOLVED")
            out.append(row)
            print(row, flush=True)
    return out


def main():
    what = sys.argv[1:] or ["map", "scan", "pmin", "r10", "escan"]
    table = [("map", main_map), ("scan", boundary_scan), ("pmin", pmin_control), ("r10", r10_spot),
             ("escan", e_scan), ("pminmap", pmin_map)]
    table += [(f"cmap{g}{f}", (lambda g=g, f=f: complete_map(g, f))) for g in "UD" for f in (4, 8)]
    for key, fn in table:
        if key in what:
            path = HERE / "results" / f"probe4_{key}.json"
            path.parent.mkdir(exist_ok=True)
            path.write_text(json.dumps(fn(), indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
