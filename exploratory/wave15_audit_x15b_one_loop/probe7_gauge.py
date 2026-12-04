"""Probe 7: heterotic tree gauge line, Track 15B (1/alpha_4 = 4v/g_s^2) versus Track 15C (v/g_s^2 + 6t).

Conventions (stated, symbolic):
  2 kappa_10^2 = (2 pi)^7 alpha'^4 g_s^2           closed-string normalisation of g_s
  kappa_10^2   = (alpha'/4) g_10^2                  heterotic gauge-gravity relation (level one)
  V_6          = (2 pi sqrt(alpha'))^6 v            string-frame volume in string units
  kappa_4^2 = kappa_10^2 / V_6,  g_4^2 = g_10^2 / V_6,  alpha_4 = g_4^2 / (4 pi)
The derived 1/alpha_4 is compared with both tracks, and the implied G_N(alpha', alpha_4) with the
textbook heterotic relation G_N = alpha' alpha_GUT / 8. Windows at alpha = 1/25 and g_s < 1 follow.
"""

from __future__ import annotations

import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent


def main():
    ap, gs, v, t = sp.symbols("alpha_p g_s v t", positive=True)
    k10sq = (2 * sp.pi) ** 7 * ap ** 4 * gs ** 2 / 2
    g10sq = 4 * k10sq / ap
    V6 = (2 * sp.pi * sp.sqrt(ap)) ** 6 * v
    k4sq = k10sq / V6
    g4sq = g10sq / V6
    alpha4 = g4sq / (4 * sp.pi)
    inv_alpha = sp.simplify(1 / alpha4)
    GN = sp.simplify(k4sq / (8 * sp.pi))
    GN_ratio = sp.simplify(GN / (ap * alpha4))  # should be 1/8
    # what 15B's line implies for G_N with the same kappa_4
    alpha4_15b = gs ** 2 / (4 * v)
    GN_ratio_15b = sp.simplify(GN / (ap * alpha4_15b))
    # windows at alpha = 1/25, g_s < 1
    tree_15b_vmax = sp.Rational(25, 4)
    tree_vmax = sp.Integer(25)
    tstar = sp.nsolve(3 * t ** 3 + 6 * t - 25, t, 1.7)
    v_window_15c = (3, float(3 * tstar ** 3))
    out = dict(
        conventions=dict(kappa10_sq=str(k10sq), g10_sq=str(g10sq), V6=str(V6)),
        derived_inverse_alpha4=str(inv_alpha),
        derived_matches_15c_tree_piece=bool(sp.simplify(inv_alpha - v / gs ** 2) == 0),
        derived_matches_15b=bool(sp.simplify(inv_alpha - 4 * v / gs ** 2) == 0),
        ratio_15b_over_derived=str(sp.simplify((4 * v / gs ** 2) / inv_alpha)),
        GN_over_alphap_alpha4=str(GN_ratio),
        GN_over_alphap_alpha4_if_15b_line=str(GN_ratio_15b),
        textbook_GN_over_alphap_alphaGUT="1/8",
        window_15b_tree_line=dict(v_min=0, v_max=float(tree_15b_vmax)),
        window_correct_tree_only=dict(v_min=0, v_max=float(tree_vmax)),
        window_15c_linear=dict(t_star=float(tstar), v_min=v_window_15c[0], v_max=v_window_15c[1],
                               condition="3 t^3/g_s^2 + 6 t = 25, g_s < 1, t > 1, v = 3 t^3"),
    )
    path = HERE / "results" / "probe7.json"
    path.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
