"""Audit X19E probe 3: dps/nmax convergence of the auditor's MST gains at every best witness.

Re-evaluates |R|^2 - 1 at each spin/mode best fraction with (dps, nmax) = (45, 70) and
records the difference from the production (30, 40) value in kerr_gains_own.json as
"convergence_delta". Also records the 19E witness gain for comparison (from
inputs/kerr_and_gain_42eb74a.json). Run: python3 -B kerr_convergence.py
"""

import json
import os
import sys
import time
from pathlib import Path

for name, cap in {"OMP_NUM_THREADS": "2", "OPENBLAS_NUM_THREADS": "2", "MKL_NUM_THREADS": "2",
                  "TORCH_NUM_THREADS": "4", "PYTHONDONTWRITEBYTECODE": "1"}.items():
    os.environ[name] = cap
sys.dont_write_bytecode = True

import mpmath as mp

from kerr_mst import MST, set_precision

ROOT = Path(__file__).resolve().parent
HIGH = (45, 70)


def load_guard():
    while os.getloadavg()[0] > 24:
        print(f"load {os.getloadavg()[0]:.1f} > 24, waiting", flush=True)
        time.sleep(30)


def main():
    path = ROOT / "kerr_gains_own.json"
    gains = json.loads(path.read_text())
    t0 = time.time()
    for label, entry in gains["spins"].items():
        load_guard()
        a = mp.mpf(entry["a"])
        for key, mode in entry["modes"].items():
            ell, m = (int(x) for x in key.split(","))
            best = [s for s in mode["samples"] if s["fraction"] == mode["best_fraction"]][0]
            set_precision(HIGH[0])
            rp = 1 + mp.sqrt(1 - a * a)
            omega = mp.mpf(mode["best_fraction"]) * m * a / (2 * rp)
            res = MST(a, omega, ell, m, nmax=HIGH[1]).amplification(
                mp.mpc(best["nu_re"], best["nu_im"]))
            high = float(mp.sqrt(1 + res["Z_hor"]))
            mode["convergence_high"] = {"dps": HIGH[0], "nmax": HIGH[1], "gain": high,
                                        "flux_mismatch": float(abs(res["Z_inf"] - res["Z_hor"]))}
            mode["convergence_delta"] = abs(high - mode["best_gain"])
            print(f"{label} ({key}) delta {mode['convergence_delta']:.3e}; t={time.time()-t0:.0f}s",
                  flush=True)
    gains["convergence"] = {"high": list(HIGH), "production": [30, 40]}
    path.write_text(json.dumps(gains, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
