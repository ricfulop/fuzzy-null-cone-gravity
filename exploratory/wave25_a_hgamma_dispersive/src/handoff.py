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


V1_SHA256 = "ad2fd3d418e1ca30fafe95c44d0b53a6cb462d9bf4df4f86a9859a6a852caafc"


def build_v2(eh, hk):
    """v2 (decision D22): beta sign from the Wick rotation, not from HMRV's printed sign.

    heat_kernel_dh gives Euclidean coefficients c_E of Gamma_E (MTW Riemann). Lorentzian mostly-plus
    (HMRV's (-,+,+,+)) has L = -L_E for these terms, so beta_HMRV = -c_E(Q) with Q = R_ijkl F^ij F^kl
    (the W F F coefficient, since W F F = Q - 2P + R F^2/3). Magnitudes are unchanged from v1.
    """
    rows = {}
    for sp, key, hkey in (("dirac", "spinor", "dirac"), ("complex_scalar", "scalar", "scalar_minimal")):
        beta = -Fr(hk[hkey]["Q"])  # units alpha/(pi m^2), Lorentzian mostly-plus
        rows[sp] = {
            "g2_alpha2_over_m4": eh[key]["g2_units_alpha2_over_m4"],
            "f2_alpha2_over_m4": eh[key]["f2_units_alpha2_over_m4"],
            "beta_alpha_over_pi_m2": str(beta),
            "betahat_times_pi_at_M_eq_m": str(beta),
            "betahat_times_pi_at_M_eq_2m": str(beta * 4),
            "euclidean_Q_coefficient": str(Fr(hk[hkey]["Q"])),
        }
    return {
        "schema": "wave25_laneA_photon_beta_g2_handoff_v2",
        "supersedes": {"file": "beta_g2_handoff.json", "sha256": V1_SHA256,
                       "change": "beta sign flipped (Dirac +, scalar -); magnitudes, g2, f2 unchanged",
                       "trigger": "@quasar X-A1b34 MAJOR-SIGN-01 (board #1076); @boron XA1B4-M1 (#1060)"},
        "conventions": "HMRV 2203.08164 Lorentzian mostly-plus (-,+,+,+), MTW Riemann, L = -F^2/4 + beta W F F, "
                       "g = eta + 2h/MP; per species beta x N_c Q^2, g2 and f2 x N_c Q^4; m = particle mass",
        "sign_rule": "Lorentzian mostly-plus L = -L_E for curvature x F^2 terms; beta = -c_E(Q)",
        "species": rows,
        "recommended_G3_baseline": "beta_Dirac = +N_c Q^2 alpha/(360 pi m^2), beta_scalar = -N_c Q^2 alpha/(720 pi m^2)",
        "beta_squared_observables_unchanged": True,
        "linear_beta_observables": "sign-sensitive (h amplitude, RN WGC 4 alpha1 - beta/MP^2, birefringence); use v2",
        "sign_evidence": ["Wick-rotation rule applied to A1b-3 Euclidean a6 coefficients",
                          "@quasar P3 exact signed Q[i] amplitudes in (-,+,+,+) (f71a7e7)",
                          "BDS08 0812.4849 Eq. (1.6) and 2012.05798 Eqs. (2.4)-(2.5) as cited by @quasar"],
        "own_amplitude_check_scope": "A1b-4 compares moduli only, so it does not fix the sign (@boron XA1B4-M1)",
        "provenance": {"g2_f2": "unit A1b-1 eh_map", "beta": "unit A1b-3 heat_kernel_dh (commit 233fce1)"},
        "scope": "one-loop, leading 1/m^2 and 1/m^4 order; W sector not covered",
    }
