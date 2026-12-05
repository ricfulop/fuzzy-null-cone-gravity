"""Lane A handoff for the gate owner (G2/G3 rows): per-species g2, f2, beta in HMRV conventions.

Every value is derived from this folder's computations, not typed in:
  g2, f2 from eh_map (exact Euler-Heisenberg series, unit A1b-1);
  |beta| from heat_kernel_dh (Vassilevich a_6, unit A1b-3);
  sign of beta from HMRV (3.60)-(3.61) (Dirac negative, scalar positive), which is admissible because the
  heat-kernel Dirac:scalar ratio (-2) equals the HMRV ratio, so one global convention sign maps both.
HMRV convention: metric g = eta + 2h/MP, I_g|low = -1/(MP^2 u) + g2 - 4 beta^2 u/MP^2,
beta multiplies the W F F vertex; per species multiply beta by N_c Q^2 and g2, f2 by N_c Q^4.
"""
from __future__ import annotations

from fractions import Fraction as Fr

import dh_crosscheck


def build(eh, hk):
    hm = dh_crosscheck.hmrv(2)
    mag = {"dirac": abs(Fr(hk["dirac"]["Q"])), "complex_scalar": abs(Fr(hk["scalar_minimal"]["Q"]))}
    sgn = {"dirac": 1 if hm["fermion"] > 0 else -1, "complex_scalar": 1 if hm["scalar"] > 0 else -1}
    assert Fr(hk["dirac_over_scalar_Q"]) == hm["fermion"] / hm["scalar"]
    rows = {}
    for sp, key, hkey in (("dirac", "spinor", "fermion"), ("complex_scalar", "scalar", "scalar")):
        beta = sgn[sp] * mag[sp]  # units alpha/(pi m^2)
        rows[sp] = {
            "g2_alpha2_over_m4": eh[key]["g2_units_alpha2_over_m4"],
            "f2_alpha2_over_m4": eh[key]["f2_units_alpha2_over_m4"],
            "beta_alpha_over_pi_m2": str(beta),
            "betahat_times_pi_at_M_eq_m": str(beta),
            "betahat_times_pi_at_M_eq_2m": str(beta * 4),
            "hmrv_printed_betahat_times_pi_at_M_eq_2m": str(hm[hkey] * 4),
            "hmrv_over_derived": str(hm[hkey] / beta),
        }
    return {
        "schema": "wave25_laneA_photon_beta_g2_handoff_v1",
        "conventions": "HMRV 2203.08164: g = eta + 2h/MP; per species beta x N_c Q^2, g2 and f2 x N_c Q^4; m = particle mass",
        "species": rows,
        "recommended_G3_baseline": "beta_Dirac = -N_c Q^2 alpha/(360 pi m^2), beta_scalar = +N_c Q^2 alpha/(720 pi m^2); "
                                   "HMRV-printed (x 1/2) only as sensitivity row",
        "provenance": {"g2_f2": "unit A1b-1 eh_map", "beta": "unit A1b-3 heat_kernel_dh (commit 233fce1)",
                       "independent_support": "@swift-cipher P5 cites 2012.05798v1 for the same factor 2"},
        "scope": "one-loop, leading 1/m^2 and 1/m^4 order; W sector not covered",
    }
