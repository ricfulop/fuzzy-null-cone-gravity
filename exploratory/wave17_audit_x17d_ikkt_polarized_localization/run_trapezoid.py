"""X17D Probe 1/3: independent sector table by the trapezoid rule on unsorted R^{k-1}.

Primary: step_scale = 1.0 (nominal per-direction error exp(-34)).  Error estimate:
step_scale = 1.25 and a different anchor (coordinates) at step_scale = 1.0 for the
cheap sectors.  Probe 3: central differences of log Z_SU at Omega +- delta on a
FIXED u-grid (steps frozen at the central Omega) for d log Z / d Omega.
Writes results/trapezoid.json.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import ikkt_core as c

OMEGAS = (2.0, 4.2, 8.0)
NS = (3, 4)
DELTA = 1e-3
HERE = os.path.dirname(os.path.abspath(__file__))


def run_sector(part, Om, **kw):
    t = time.process_time()
    r = c.trapezoid_sector(part, Om, **kw)
    r["cpu"] = time.process_time() - t
    return r


def main():
    out = {"method": "trapezoid rule, unsorted R^{k-1}, Gaussian eigen-coordinates, spherical cut r<=6.4",
           "omegas": list(OMEGAS), "N": list(NS), "delta": DELTA, "sectors": [], "totals": [], "derivative": []}
    t0 = time.process_time()
    for N in NS:
        for Om in OMEGAS:
            rows = []
            for part in c.partitions(N):
                prim = run_sector(part, Om)
                coarse = run_sector(part, Om, step_scale=1.25)
                k = len(part)
                alt = None
                if k > 1 and not (N == 4 and k == 4 and Om == 2.0):
                    alt = run_sector(part, Om, anchor=0)
                err_step = abs(coarse["z"] - prim["z"]) / abs(prim["z"])
                err_step_ins = abs(coarse["zins"] - prim["zins"]) / max(abs(prim["zins"]), 1e-300)
                row = {"N": N, "omega": Om, "sector": c.label(part), "k": k,
                       "z": prim["z"], "z_ins": prim["zins"], "trphi2_sector": prim["zins"] / prim["z"],
                       "npts": prim["npts"], "cpu_s": prim["cpu"] + coarse["cpu"] + (alt["cpu"] if alt else 0.0),
                       "rel_change_step1p25": err_step, "rel_change_step1p25_ins": err_step_ins,
                       "rel_change_anchor0": (abs(alt["z"] - prim["z"]) / abs(prim["z"])) if alt else None}
                rows.append(row)
                out["sectors"].append(row)
                print(json.dumps(row), flush=True)
            Z = sum(r["z"] for r in rows)
            ins = sum(r["z_ins"] for r in rows) / Z
            out["totals"].append({"N": N, "omega": Om, "Z_SU_over_PN": Z, "trphi2_SU": ins,
                                  "max_rel_change_step": max(r["rel_change_step1p25"] for r in rows)})
            # derivative identity (Probe 3): 4-point stencil on a u-grid frozen at the
            # central Omega (step 1.25), so the discretisation error is smooth in Omega.
            logs = {}
            for j in (-2, -1, 1, 2):
                Om2 = Om + j * DELTA
                tot = 0.0
                for part in c.partitions(N):
                    sec = c.Sector(part)
                    if sec.k == 1:
                        tot += c.trapezoid_sector(part, Om2)["z"]
                        continue
                    st = c.sector_steps(sec, 3.0 * Om ** 4 / 2 ** 13)
                    tot += c.trapezoid_sector(part, Om2, steps=st, step_scale=1.25)["z"]
                logs[j] = math.log(tot)
            dlog = (8 * (logs[1] - logs[-1]) - (logs[2] - logs[-2])) / (12 * DELTA)
            rhs = 3.0 * Om / 32.0 * ins
            out["derivative"].append({"N": N, "omega": Om, "dlogZ_dOmega_fd": dlog,
                                      "rhs_3Om_over_32_trphi2": rhs,
                                      "rel_diff": abs(dlog - rhs) / abs(rhs)})
            print(json.dumps(out["derivative"][-1]), flush=True)
    out["cpu_seconds_total"] = time.process_time() - t0
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "trapezoid.json"), "w") as fh:
        json.dump(out, fh, indent=1, allow_nan=False)
    print("cpu", out["cpu_seconds_total"])


if __name__ == "__main__":
    sys.exit(main())
