"""A3b G1 preflight: phase conventions of the six gamma h -> gamma h channels in the engine frame.

For each channel and beta order k, A_k(theta, phi) is divided by its closed-form modulus (G0b-pre, @basalt #1369/#1566).
G1 needs each normalized ratio to be a theta-independent constant at phi = 0 (Jacob-Wick reality up to one phase per
channel) and to rotate as exp(i (lambda_in - lambda_out) phi) or a fixed integer power in phi. Untracked, single thread,
about 3 CPU-min. Writes results/a3b_g1_phase_probe.json.
"""
from __future__ import annotations

import cmath
import math
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "src"))
import strict_json  # noqa: E402
import compton_feynman as C  # noqa: E402

SP = ("g", "h", "g", "h")
E = 0.7
THETAS = (0.6, 1.2, 1.9, 2.5)
PHIS = (0.0, 0.3)
# lam_phys = (h_gamma in, h_h in, h_gamma out, h_h out); Jacob-Wick lambda = h_gamma - h_h
CH = {
    "elastic_-1": ((1, 2, 1, 2), {0: lambda s, t, u: s * s / -t, 2: lambda s, t, u: 4 * u * s * s}),
    "elastic_3": ((1, -2, 1, -2), {0: lambda s, t, u: u * u / -t, 2: lambda s, t, u: 4 * s * u * u}),
    "flip_-1_+1": ((1, 2, -1, -2), {1: lambda s, t, u: 2 * t * t, 2: lambda s, t, u: 4 * t * (s * s + u * u)}),
    "flip_-1_-3": ((1, 2, -1, 2), {1: lambda s, t, u: 2 * s * -u}),
    "flip_-1_3": ((1, 2, 1, -2), {}),
    "flip_3_-3": ((1, -2, -1, 2), {}),
}


def mandelstam(th):
    return 4 * E * E, -2 * E * E * (1 - math.cos(th)), -2 * E * E * (1 + math.cos(th))


def split(th, ph, lam):
    a = {}
    try:
        for b in (0.0, 1.0, -1.0):
            C.BETA = b
            a[b] = C.amplitude(E, th, ph, SP, lam)
    finally:
        C.BETA = 0.0
    return {0: a[0.0], 1: (a[1.0] - a[-1.0]) / 2, 2: (a[1.0] + a[-1.0]) / 2 - a[0.0]}


def build():
    out = {}
    for name, (lam, forms) in CH.items():
        li, lo = lam[0] - lam[1], lam[2] - lam[3]
        rec = {"lam_phys": list(lam), "lambda_in_out": [li, lo], "orders": {}}
        vals = {(th, ph): split(th, ph, lam) for th in THETAS for ph in PHIS}
        for k in (0, 1, 2):
            mx = max(abs(v[k]) for v in vals.values())
            if k not in forms:
                rec["orders"][str(k)] = {"max_abs": mx, "closed_form": None}
                continue
            r0 = [vals[(th, 0.0)][k] / forms[k](*mandelstam(th)) for th in THETAS]
            mod_err = max(abs(abs(r) - 1) for r in r0)
            ph_spread = max(abs(cmath.phase(r / r0[0])) for r in r0)
            rot = [vals[(th, 0.3)][k] / vals[(th, 0.0)][k] for th in THETAS]
            n_phi = cmath.phase(rot[0]) / 0.3
            rot_spread = max(abs(r / rot[0] - 1) for r in rot)
            rec["orders"][str(k)] = {"max_abs": mx, "closed_form": True, "modulus_max_rel_err": mod_err,
                                     "phase_at_phi0_deg": math.degrees(cmath.phase(r0[0])),
                                     "phase_theta_spread_rad": ph_spread,
                                     "phi_winding_n": n_phi, "phi_rotation_theta_spread": rot_spread}
        out[name] = rec
    return {"unit": "A3b G1 preflight: engine-frame phases of the six channels", "E": E, "thetas": list(THETAS),
            "phis": list(PHIS), "channels": out}


if __name__ == "__main__":
    d = build()
    with open(os.path.join(HERE, "results", "a3b_g1_phase_probe.json"), "w") as f:
        strict_json.dump(d, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    for n, r in d["channels"].items():
        print(n, r["lambda_in_out"], {k: {kk: (round(vv, 6) if isinstance(vv, float) else vv) for kk, vv in v.items()}
                                      for k, v in r["orders"].items()})
