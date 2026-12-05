"""A3b G0b machinery probe (D48): beta^0 graviton-pole residue of the mp engine vs kit 3-point factorization.

Exact rational complex kinematics (seed 11), shift [1,2> reaches s13 = 0 (graviton exchange between gamma gamma and h h),
elastic configuration (-1,-2,+1,+2). Residue by an 8-point circle at r = 1e-3 |z*|, dps 30. Target: the kit cut
sum_h m3(1,3,P^h) m3(2,4,-P^-h) / (d s13 / dz), engine normalization -8 (D46). Writes results/a3b_g0b_bcfw_probe.json.
Untracked, single thread, about 2 CPU-min.
"""
from __future__ import annotations

import os
import random
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
import compton_feynman_mp as M  # noqa: E402
import contact_basis as CB  # noqa: E402
import g0b_bcfw as B  # noqa: E402
import g0b_kin as K  # noqa: E402


def build(dps=30, seed=11):
    E, _ = M.build()
    mp.mp.dps = dps
    lam, lt = K.spinors_mp(*CB.kinematics(random.Random(seed)))
    sp, hels = ("g", "h", "g", "h"), (-1, -2, 1, 2)
    z0 = -B.ang(lt[2], lt[0]) / B.ang(lt[2], lt[1])
    L, Lt = B.shift(lam, lt, 0, 1, z0)

    def refs(a, b):
        return [(a[(k + 1) % 4], b[(k + 1) % 4]) for k in range(4)]

    def amp(z):
        a, b = B.shift(lam, lt, 0, 1, z)
        return E.amplitude_ext(B.externals(sp, hels, a, b, refs(a, b)))

    R = B.residue(amp, z0, abs(z0) * mp.mpf("1e-3"), N=8)
    lP, ltP = B.factor_square(L, Lt, 0, 2)
    cut = B.kit_cut(("g", "g"), (hels[0], hels[2]), (0, 2), ("h", "h"), (hels[1], hels[3]), (1, 3), "h", L, Lt, lP, ltP)
    dsdz = B.ang(lam[0], lam[2]) * B.ang(lt[2], lt[1])
    ratio = R * -8 / (cut / dsdz)
    return {"unit": "A3b G0b machinery probe: beta^0 graviton-pole residue vs kit 3-point cut", "dps": dps, "seed": seed,
            "shift": "[1,2>", "pole": "s13 = 0", "config_all_out": list(hels),
            "s13_at_pole_abs": mp.nstr(abs(B.sab(L, Lt, 0, 2)), 5), "s12_at_pole": mp.nstr(B.sab(L, Lt, 0, 1), 20),
            "residue_times_minus8_over_cut_minus_1_abs": mp.nstr(abs(ratio - 1), 5),
            "pass_1e-20": bool(abs(ratio - 1) < mp.mpf(10) ** -20)}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g0b_bcfw_probe.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(strict_json.dumps(d, indent=1))
