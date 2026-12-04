"""Probe 5: spin support, the J = 192 ray, and causal-diamond regulated convergence.

(a) J = 192 single-ray penalty of Track 15B's 4x separators (bare and cut-matched), re-evaluated
    on the audit's rebuild and by an independent 30-digit mpmath quadrature.
(b) Uncut spin convergence: every spin J <= Jmax on the 8x mass grid, q0 in {1e-4, 4e-4}.
(c) Gate 2's own 16x spin rule (J <= 192).
(d) Diamond-regulated (Paper II bootstrap truncation, b = 2J/sqrt(x) <= b_D) with complete spins.
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
import numpy as np

import exact as ex
import ircore as ic
import pipeline as pl

HERE = Path(__file__).resolve().parent
CERTS_15B = Path("/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/"
                 "wave15-track15b-ir-matched-1loop-graviton-2026-12-02/certificates.json")


def mp_ray_b3(y, j, x, q0, kind, p_min=0.01, p_max=0.995, r=8):
    """30-digit contraction of y with one restricted ray (B3 rows + cf3 + cf5)."""
    mp.mp.dps = 30
    x, q0, pmin, pmax = mp.mpf(x), mp.mpf(q0), mp.mpf(p_min), mp.mpf(p_max)
    yv = [mp.mpf(v.numerator) / v.denominator for v in y]
    if kind == "opp":
        ref = mp.jacobi(j - 4, 0, 8, 1 - 2 * q0 / x)
        c = q0 - x
    else:
        ref = mp.legendre(j, 1 - 2 * q0 / x)

    def b3(p):
        q = p * p
        if kind == "opp":
            a = mp.jacobi(j - 4, 0, 8, 1 - 2 * q / x)
            return a / (x * (x - q)) + q * ref / (x * c * (c - q))
        a = mp.legendre(j, 1 - 2 * q / x)
        return a / x ** 2 - q * ref / (x * x * (x - q))

    def smear(p):
        u = 2 * p / pmax - 1
        return sum(yv[k] * mp.chebyt(k, u) for k in range(r + 1)) * (pmax - p) ** 4 * p * b3(p)

    nodes = mp.linspace(pmin, pmax, 200)
    val = mp.quad(smear, nodes)
    if kind == "opp":
        val += yv[r + 1] * (-ref / (x * c)) + yv[r + 2] * (-ref / (x * c ** 3))
    else:
        val += yv[r + 1] * ref / x ** 2 + yv[r + 2] * ref / x ** 4
    return val


def j192():
    certs = json.loads(CERTS_15B.read_text())
    B = ic.build(r=8, q0=1e-4, E=0.01, factor=16)
    out = {}
    for key, mode in (("r8q1x16Cutmatched", "cut_matched"), ("r8q1x16None", "none")):
        y = [F(v) for v in certs[key]["y"]]
        rr, caps, imp, meta, b, C = pl.restricted_system(B, mode)
        a = np.array([float(ex.exact_dot(row, y)) for row in rr])
        cost = np.maximum(0, -a) * caps
        i = int(np.argmax(cost))
        kind, j, x = meta[i]
        a_mp = mp_ray_b3(y, j, x, 1e-4, kind)
        out[key] = dict(worst_ray=[kind, j, float(x)], impact=float(imp[i]), contraction=float(a[i]),
                        cap=float(caps[i]), penalty=float(cost[i]),
                        contraction_mpmath_30digit=float(a_mp), penalty_mpmath=float(max(0, -a_mp) * caps[i]),
                        total_adverse_budget=float(np.sum(cost)), rhs_pairing=float(ex.exact_dot(b, y)),
                        deficit_on_16x=float(-(float(ex.exact_dot(b, y)) + np.sum(cost))),
                        claimed_penalty_15b=certs[key]["worst_cap_cost"])
        print(key, out[key], flush=True)
    return out


def summarize(rec):
    far = rec.get("farkas", {})
    wit = rec.get("witness", {})
    chk = wit.get("check", {})
    return dict(verdict=rec["verdict"], farkas_deficit=far.get("exact_deficit"),
                robust_deficit=far.get("robust_deficit"), worst_ray=far.get("worst_ray"),
                witness_wave_norm=chk.get("wave_norm"), witness_wilson=chk.get("wilson"),
                phase1=rec.get("phase1", {}).get("phase"))


def spin_convergence():
    out = []
    for r in (8, 10):
        for q0 in (1e-4, 4e-4):
            for jm in (96, 110, 120, 124, 130, 150, 192, 300, 600):
                t0 = time.time()
                B = ic.build(r=r, q0=q0, E=0.01, factor=8, spins=ic.complete_spins(jm))
                for mode in ("cut_matched", "none"):
                    _, rec = pl.verdict(B, mode, do_phase=False)
                    row = dict(R=r, q0=q0, E=0.01, masses="8x", jmax=jm, mode=mode, **summarize(rec),
                               seconds=round(time.time() - t0, 1))
                    out.append(row)
                    print(row, flush=True)
    return out


def gate2_rule_16x():
    out = []
    for r in (8, 10):
        for q0 in (1e-4, 4e-4):
            B = ic.build(r=r, q0=q0, E=0.01, factor=16)
            for mode in ("cut_matched", "none"):
                _, rec = pl.verdict(B, mode, do_phase=False)
                row = dict(R=r, q0=q0, E=0.01, masses="16x", jmax=192, spin_rule="gate2", mode=mode, **summarize(rec))
                out.append(row)
                print(row, flush=True)
    return out


def diamond():
    out = []
    for q0 in (1e-4, 4e-4):
        for factor in (4, 8):
            B0 = ic.build(r=8, q0=q0, E=0.01, factor=factor, spins=ic.complete_spins(600))
            for cut in (30, 45, 60, 80, 100, 150, 200, 300):
                B = dict(B0, rays=ic.select(B0["rays"], cut))
                _, rec = pl.verdict(B, "cut_matched", do_phase=False)
                row = dict(R=8, q0=q0, E=0.01, masses=f"{factor}x", jmax=600, b_D=cut, mode="cut_matched",
                           **summarize(rec))
                out.append(row)
                print(row, flush=True)
    return out


def critical_cutoff(factor=4):
    """Where does the diamond obstruction end? Compare with the first zero of the reference Legendre
    factor, P_J(1 - 2 q0/x) ~ J0(b sqrt(q0)) with b = 2J/sqrt(x): b_* = 2.405/sqrt(q0)."""
    from scipy.special import jn_zeros
    j01 = float(jn_zeros(0, 1)[0])
    out = []
    for q0, E in ((1e-4, 0.01), (2e-4, 0.02), (4e-4, 0.02)):
        bstar = j01 / np.sqrt(q0)
        B0 = ic.build(r=8, q0=q0, E=E, factor=factor, spins=ic.complete_spins(600))
        for f in (0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.25):
            cut = float(f * bstar)
            B = dict(B0, rays=ic.select(B0["rays"], cut))
            _, far = pl.farkas(B, "cut_matched")
            row = dict(q0=q0, E=E, refinement=factor, jmax=600, b_D=cut, b_D_over_bessel_zero=f,
                       bessel_zero_b=bstar, exact_deficit=far.get("exact_deficit"), worst_ray=far.get("worst_ray"))
            out.append(row)
            print(row, flush=True)
    return out


def main():
    what = sys.argv[1:] or ["j192", "spin", "g16", "diamond", "bcrit"]
    for key, fn in (("j192", j192), ("spin", spin_convergence), ("g16", gate2_rule_16x), ("diamond", diamond),
                    ("bcrit", critical_cutoff)):
        if key in what:
            path = HERE / "results" / f"probe5_{key}.json"
            path.parent.mkdir(exist_ok=True)
            path.write_text(json.dumps(fn(), indent=1, allow_nan=False, default=float) + "\n")


if __name__ == "__main__":
    main()
