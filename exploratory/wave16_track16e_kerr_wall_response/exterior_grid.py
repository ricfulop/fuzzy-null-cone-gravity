"""Exterior s = -2, l = m = 2 scattering data on frequency grids (from-scratch Teukolsky solver).

Writes data/bh_grid_<tag>.json with, per frequency: flux-normalised R_inf, T_inf (wave from infinity),
R_bh, T_bh (wave from the horizon side), the greybody factor, conservation residuals and the
Wronskian mismatch.  Complex numbers are stored as [re, im].

Phase convention for the horizon side (decisions.tsv D07): the real-positive flux normalisation of the
Teukolsky near-horizon basis {Delta^2 e^{-ik r*}, e^{+ik r*}} produces a spurious pi jump of R_bh at
k = omega - m Omega_H = 0.  The stored field "R_bh_c" = sgn(k) R_bh is continuous through the
superradiant threshold and is the one used for wall matching.  The residual basis dependence of the
phase is measured at a = 0 against the Regge-Wheeler basis (convention_check in echo.py).

Usage: python exterior_grid.py [tags...]   tags in {a0p69, a0p79, a0teuk, a0rw, holdout}
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

import kerr_core as kc
import teukolsky_radial as tr

DATA = "data"
SPINS = {"a0p69": 0.69, "a0p79": 0.79}


def base_grid(a, with_threshold=True):
    w = list(np.round(np.concatenate([[0.005, 0.01, 0.02], np.linspace(0.03, 0.30, 28),
                                      np.arange(0.305, 1.0001, 0.005), np.arange(1.025, 2.4001, 0.025)]), 6))
    if with_threshold and a > 0:
        mO = 2 * kc.omega_h(a)
        for d in (-0.004, -0.002, -0.001, -0.0005, 0.0005, 0.001, 0.002, 0.004):
            w.append(round(mO + d, 9))
        w = [x for x in w if abs(x - mO) >= 4.9e-4]
    return sorted(set(w))


def holdout_grid(a):
    rng = np.random.default_rng(20261203)
    return sorted(set(np.round(rng.uniform(0.06, 2.3, 8), 7).tolist()))


def c2l(z):
    z = complex(z)
    return [z.real, z.imag]


def teukolsky_row(a, w):
    t0 = time.time()
    p = tr.teukolsky_problem(a, w, -2, 2, 2)
    S = tr.smatrix(p)
    k = float(p.k)
    sg = 1.0 if k > 0 else -1.0
    return {"omega": float(w), "k": k, "A": c2l(p.A),
            "R_inf": c2l(S["R_inf"]), "T_inf": c2l(S["T_inf"]), "R_bh": c2l(S["R_bh"]), "T_bh": c2l(S["T_bh"]),
            "R_bh_c": c2l(sg * complex(S["R_bh"])),
            "greybody": float(S["greybody"]), "cons_inf": float(abs(S["cons_inf"])),
            "cons_bh": float(abs(S["cons_bh"])), "wronskian_mismatch": float(S["wronskian_mismatch"]),
            "asym_err": float(S["amps"]["asym_err"]), "seconds": round(time.time() - t0, 3)}


def rw_row(w):
    t0 = time.time()
    p = tr.regge_wheeler_problem(w, 2)
    am = tr.solve_amplitudes(p)
    Yi, Yo, Cu, Cr = (complex(am[x]) for x in ("Y_in", "Y_out", "C_up", "C_ref"))
    R_inf, T_inf, R_bh, T_bh = Yo / Yi, 1 / Yi, Cr / Cu, 1 / Cu
    return {"omega": float(w), "k": float(w), "R_inf": c2l(R_inf), "T_inf": c2l(T_inf), "R_bh": c2l(R_bh),
            "T_bh": c2l(T_bh), "R_bh_c": c2l(R_bh), "greybody": abs(T_inf) ** 2,
            "cons_inf": abs(abs(R_inf) ** 2 + abs(T_inf) ** 2 - 1), "cons_bh": abs(abs(R_bh) ** 2 + abs(T_bh) ** 2 - 1),
            "wronskian_mismatch": 0.0, "asym_err": float(am["asym_err"]), "seconds": round(time.time() - t0, 3)}


def run(tag):
    if tag in SPINS:
        a = SPINS[tag]
        grid, fn, meta = base_grid(a), (lambda w: teukolsky_row(a, w)), {"a": a, "basis": "teukolsky_flux"}
    elif tag == "a0teuk":
        grid, fn, meta = base_grid(0.0, False), (lambda w: teukolsky_row(0.0, w)), {"a": 0.0, "basis": "teukolsky_flux"}
    elif tag == "a0rw":
        grid, fn, meta = base_grid(0.0, False), rw_row, {"a": 0.0, "basis": "regge_wheeler"}
    elif tag.startswith("holdout_"):
        a = SPINS[tag.split("_", 1)[1]]
        grid, fn, meta = holdout_grid(a), (lambda w: teukolsky_row(a, w)), {"a": a, "basis": "teukolsky_flux"}
    else:
        raise SystemExit("unknown tag " + tag)
    rows = []
    t0 = time.time()
    for i, w in enumerate(grid):
        rows.append(fn(w))
        if i % 20 == 0:
            print(tag, i, len(grid), w, round(time.time() - t0, 1), flush=True)
    meta.update({"l": 2, "m": 2, "s": -2, "n_points": len(rows), "dps": tr.DPS,
                 "max_cons_inf": max(r["cons_inf"] for r in rows), "max_cons_bh": max(r["cons_bh"] for r in rows),
                 "max_wronskian_mismatch": max(r["wronskian_mismatch"] for r in rows),
                 "wall_seconds": round(time.time() - t0, 1)})
    with open(f"{DATA}/bh_grid_{tag}.json", "w") as fh:
        json.dump({"meta": meta, "rows": rows}, fh, allow_nan=False, indent=1)
    print("done", tag, meta, flush=True)


if __name__ == "__main__":
    for tag in sys.argv[1:] or ["a0p69", "a0p79", "a0teuk", "a0rw", "holdout_a0p69", "holdout_a0p79"]:
        run(tag)
