"""Side check: tree-level heterotic string scale normalisation (own code).

Standard level-one relation (Polchinski Vol. II eq. 12.3.36, g_10^2 = 4 kappa_10^2 / alpha'; after
compactification kappa_4^2 / g_4^2 = alpha'/4):  G_N = kappa_4^2 / (8 pi) = alpha' g_4^2 / (32 pi),
hence M_s = 1/sqrt(alpha') = g_4 M_red / 2  (M_red = (8 pi G_N)^(-1/2)).
Discriminator: Kaplunovsky's threshold scale M_string = 2 e^((1-gamma)/2) 3^(-3/4) / sqrt(2 pi alpha')
= 5.27e17 g GeV (hep-th/9205070) is reproduced only with the 1/(32 pi) relation.
Gate 4 used G_N = alpha' g^2/(8 pi), i.e. M_s = g M_red.

Volume: with V_6 = (2 pi sqrt(alpha'))^6 v and 2 kappa_10^2 = (2 pi)^7 alpha'^4 g_s^2,
M_red^2 = v / (pi alpha' g_s^2), so M_s/M_red = g_s sqrt(pi/v)  (Gate 4 agrees with this step).
Usage: python3 probe_string_scale.py [--out string_scale_results.json]
"""
import argparse
import json
from math import exp, pi, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
EULER_GAMMA = 0.5772156649015329
M_RED = 2.435e18          # GeV, Gate 4's input
M_PL = M_RED * sqrt(8 * pi)
ALPHA4 = 1 / 25


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=HERE / "string_scale_results.json")
    a = ap.parse_args()
    g = sqrt(4 * pi * ALPHA4)
    kap = 2 * exp((1 - EULER_GAMMA) / 2) * 3 ** (-0.75)
    out = {"g4": g, "M_red_GeV": M_RED, "M_Pl_GeV": M_PL}
    for label, denom in (("standard_32pi", 32 * pi), ("gate4_8pi", 8 * pi)):
        alpha_p = denom / (M_PL ** 2 * g ** 2)       # alpha' from G_N = alpha' g^2 / denom, G_N = 1/M_Pl^2
        ms = 1 / sqrt(alpha_p)
        kaplunovsky_coeff = kap / sqrt(2 * pi * alpha_p) / g
        # M_s/M_red = g_s sqrt(pi/v)  ->  v = pi g_s^2 (M_red/M_s)^2 ; bound at g_s < 1
        v_bound = pi * (M_RED / ms) ** 2
        out[label] = {"M_s_GeV": ms, "M_s_over_M_red": ms / M_RED, "kaplunovsky_coeff_GeV_per_g": kaplunovsky_coeff,
                      "v_upper_if_g_s_below_one": v_bound}
    out["kaplunovsky_published_GeV_per_g"] = 5.27e17
    out["standard_reproduces_kaplunovsky"] = abs(out["standard_32pi"]["kaplunovsky_coeff_GeV_per_g"] / 5.27e17 - 1) < 2e-3
    out["gate4_reproduces_kaplunovsky"] = abs(out["gate4_8pi"]["kaplunovsky_coeff_GeV_per_g"] / 5.27e17 - 1) < 2e-3
    out["gate4_claims"] = {"M_s_GeV": 1.73e18, "v_upper": 6.25}
    out["reading"] = ("factor 2 in M_s (8.6e17 GeV, not 1.73e18) and factor 4 in the volume bound (v < 25, not 6.25); "
                      "illustrative numbers only, no Gate 4 verdict depends on them")
    a.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
