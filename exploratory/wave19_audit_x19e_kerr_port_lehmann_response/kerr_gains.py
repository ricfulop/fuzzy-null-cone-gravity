"""Audit X19E probe 3: independent Kerr barrier gains on the frozen witness grid.

For every distinct frozen spin (GW250114 median and marginal 5/95% endpoints, GW150914
a = 0.69, GW190519_153544 a = 0.79) and every frozen channel (2,2), (2,1), (3,3):
  * |R| = sqrt(1+Z) at the five frozen fractions 0.25..0.875 of m Omega_H (MST, both routes);
  * the band maximum sup_{0<omega<m Omega_H} |R| by golden-section search in omega;
  * the k=0 zero and a near-bottom point to show Z > 0 across the open band.
Writes kerr_gains_own.json. Run with python3 -B kerr_gains.py (one process, ~10-20 min).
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
FRACTIONS = (0.25, 0.5, 0.625, 0.75, 0.875)
MODES = ((2, 2), (2, 1), (3, 3))
DPS = 30
NMAX = 40


def frozen_spins():
    pre = json.loads((ROOT / "inputs" / "prereg_19e_2baf373.json").read_text())
    ev = pre["events"]
    gw = ev["GW250114_082203"]["final_spin"]
    return {"GW250114_spin_lo": gw[0], "GW250114_median": gw[1], "GW250114_spin_hi": gw[2],
            "GW150914": ev["GW150914"]["a"], "GW190519_153544": ev["GW190519_153544"]["a"]}


def load_guard():
    while os.getloadavg()[0] > 24:
        print(f"load {os.getloadavg()[0]:.1f} > 24, waiting", flush=True)
        time.sleep(30)


def evaluate(a, omega, ell, m, guess=None):
    set_precision(DPS)
    solver = MST(a, omega, ell, m, nmax=NMAX)
    try:
        res = solver.amplification(guess)
        ok = abs(res["Z_inf"] - res["Z_hor"]) <= mp.mpf("1e-14") * max(1, abs(res["Z_inf"]))
        if not ok and guess is not None:
            raise ArithmeticError
    except (ArithmeticError, ValueError, ZeroDivisionError):
        res = solver.amplification(None)
    z_inf, z_hor = res["Z_inf"], res["Z_hor"]
    return {"omega": float(omega), "nu_re": float(res["nu"].real), "nu_im": float(res["nu"].imag),
            "lambda": float(res["lambda"]), "Z_inf": float(z_inf), "Z_hor": float(z_hor),
            "flux_mismatch": float(abs(z_inf - z_hor)),
            "gain": float(mp.sqrt(1 + z_hor)), "nu": res["nu"]}


def band_max(a, ell, m, omega_h, start_nu):
    """Golden-section maximum of Z(omega) on (0.55, 0.9999) m Omega_H."""
    phi = (mp.sqrt(5) - 1) / 2
    lo, hi = mp.mpf("0.55"), mp.mpf("0.9999")
    nu = start_nu
    cache = {}

    def f(x):
        nonlocal nu
        key = mp.nstr(x, 20)
        if key not in cache:
            out = evaluate(a, x * m * omega_h, ell, m, guess=nu)
            nu = out["nu"]
            cache[key] = out
        return cache[key]["Z_hor"]

    c, d = hi - phi * (hi - lo), lo + phi * (hi - lo)
    fc, fd = f(c), f(d)
    for _ in range(28):
        if fc > fd:
            hi, d, fd = d, c, fc
            c = hi - phi * (hi - lo)
            fc = f(c)
        else:
            lo, c, fc = c, d, fd
            d = lo + phi * (hi - lo)
            fd = f(d)
    x = (lo + hi) / 2
    out = evaluate(a, x * m * omega_h, ell, m, guess=nu)
    out["fraction"] = float(x)
    out.pop("nu")
    return out


def main():
    result = {"method": "MST series, Sasaki-Tagoshi LRR 2003 Sec. 4; mpmath dps=%d, |n|<=%d" % (DPS, NMAX),
              "fractions": list(FRACTIONS), "spins": {}}
    t0 = time.time()
    for label, a in frozen_spins().items():
        load_guard()
        a = mp.mpf(a)
        rp = 1 + mp.sqrt(1 - a * a)
        omega_h = a / (2 * rp)
        entry = {"a": float(a), "Omega_H": float(omega_h), "modes": {}}
        for ell, m in MODES:
            rows = []
            nu = None
            for frac in FRACTIONS:
                out = evaluate(a, frac * m * omega_h, ell, m, guess=nu)
                nu = out["nu"]
                out["fraction"] = frac
                rows.append(out)
            best = max(rows, key=lambda r: r["gain"])
            peak = band_max(a, ell, m, omega_h, nu)
            low = evaluate(a, mp.mpf("0.05") * m * omega_h, ell, m)
            low["fraction"] = 0.05
            low.pop("nu")
            edge = evaluate(a, mp.mpf("0.999999") * m * omega_h, ell, m, guess=nu)
            edge["fraction"] = 0.999999
            edge.pop("nu")
            for r in rows:
                r.pop("nu")
            entry["modes"][f"{ell},{m}"] = {"samples": rows, "best_fraction": best["fraction"],
                                            "best_gain": best["gain"], "band_max": peak,
                                            "near_bottom": low, "near_corotation": edge}
            print(f"{label} ({ell},{m}) best {best['gain']:.12f} peak {peak['gain']:.12f} "
                  f"at {peak['fraction']:.4f}; t={time.time()-t0:.0f}s", flush=True)
        result["spins"][label] = entry
    (ROOT / "kerr_gains_own.json").write_text(json.dumps(result, indent=2, sort_keys=True,
                                                         allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
