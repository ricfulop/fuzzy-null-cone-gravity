"""A3b G0b (D50): A1b-4 gamma gamma h 3-point amplitudes on complex kinematics, in the kit normalization.

Minimal: A1b-4 / kit m3 = -1/4 (the (1/sqrt 2)^4 polarization normalization) on both MHV and anti-MHV kinematics.
beta W F F (beta = 1, kappa/2 = 1): A1b-4 gives -(1/2)[13]^2[23]^2 for (gamma+ gamma+ h+) and -(1/2)<13>^2<23>^2 for
(gamma- gamma- h-); every mixed-helicity configuration vanishes. In the kit normalization (divide by -1/4):
A3_beta(1+,2+,3h+) = 2 beta [13]^2 [23]^2 and A3_beta(1-,2-,3h-) = 2 beta <13>^2 <23>^2. Writes results/a3b_g0b_beta3.json.
"""
from __future__ import annotations

import os
import random
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
import beta3_mp as B  # noqa: E402
import treekit as T  # noqa: E402

MIXED = [(1, -1, 2), (1, -1, -2), (1, 1, -2), (-1, -1, 2), (-1, 1, 2)]


def build(dps=40, seed=5, n=3):
    mod, _ = B.build()
    mp.mp.dps = dps
    rng = random.Random(seed)
    ref = ([mp.mpc(3, 1), mp.mpc(-2, 5)], [mp.mpc(1, -4), mp.mpc(7, 2)])
    dev = {"min_over_kit_plus_quarter": mp.mpf(0), "beta_pp_over_sq_plus_half": mp.mpf(0),
           "beta_mm_over_ang_plus_half": mp.mpf(0), "beta_mixed_rel": mp.mpf(0)}
    for kind in ("sq", "ang"):
        for _ in range(n):
            l, lt = B.kin3(rng, kind)
            hm = (1, -1, 2) if kind == "sq" else (1, -1, -2)
            m = B.amp3(mod, "min", hm, l, lt, ref)
            dev["min_over_kit_plus_quarter"] = max(dev["min_over_kit_plus_quarter"],
                                                   abs(m / T.m3(["g", "g", "h"], list(hm), l, lt) + mp.mpf(1) / 4))
            if kind == "sq":
                b = B.amp3(mod, "beta", (1, 1, 2), l, lt, ref)
                form = B.ang(lt[0], lt[2]) ** 2 * B.ang(lt[1], lt[2]) ** 2
                dev["beta_pp_over_sq_plus_half"] = max(dev["beta_pp_over_sq_plus_half"], abs(b / form + mp.mpf(1) / 2))
            else:
                b = B.amp3(mod, "beta", (-1, -1, -2), l, lt, ref)
                form = B.ang(l[0], l[2]) ** 2 * B.ang(l[1], l[2]) ** 2
                dev["beta_mm_over_ang_plus_half"] = max(dev["beta_mm_over_ang_plus_half"], abs(b / form + mp.mpf(1) / 2))
            for h in MIXED:
                dev["beta_mixed_rel"] = max(dev["beta_mixed_rel"], abs(B.amp3(mod, "beta", h, l, lt, ref)) / abs(b))
    tol = mp.mpf(10) ** -(dps - 8)
    tol_mixed = mp.mpf(10) ** -(dps - 15)  # mixed configurations are pure cancellations (~10 digits lost; 4.6e-30 at dps 40, 3.5e-50 at dps 60)
    return {"unit": "A3b G0b: A1b-4 gamma gamma h 3-point vertices in kit normalization", "dps": dps, "seed": seed,
            "points_per_kind": n, "max_deviations": {k: mp.nstr(v, 5) for k, v in dev.items()},
            "kit_normalized_beta_3pt": {"(+1,+1,+2)": "2 beta [13]^2 [23]^2", "(-1,-1,-2)": "2 beta <13>^2 <23>^2",
                                        "mixed": "0"},
            "tolerances": {"ratios": mp.nstr(tol, 3), "mixed": mp.nstr(tol_mixed, 3)},
            "pass": bool(all(v < (tol_mixed if k == "beta_mixed_rel" else tol) for k, v in dev.items()))}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g0b_beta3.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
