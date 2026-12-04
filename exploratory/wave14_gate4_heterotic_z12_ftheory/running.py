"""Piecewise two-loop gauge running with a one-loop third-family closure."""
from fractions import Fraction as F
from math import log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


MZ = 91.1876
MSUSY = 1000.0
TAN_BETA = 10.0
ALPHA_EM_INV = 127.955
SIN2_W = 0.2312
ALPHA_S = 0.1180
# Approximate SM top, bottom, and tau at M_Z for a running control.
Y_MZ = (0.99, 0.016, 0.010)
M_STRING_REFERENCE = 5e17

# GUT normalized g1. Columns of C and Y_GAUGE follow (top, bottom, tau)
# and (g1, g2, g3), respectively.
SM = {
    "b": (F(41, 10), F(-19, 6), -7),
    "B": ((F(199, 50), F(27, 10), F(44, 5)),
          (F(9, 10), F(35, 6), 12), (F(11, 10), F(9, 2), -26)),
    "C": ((F(17, 10), F(1, 2), F(3, 2)), (F(3, 2), F(3, 2), F(1, 2)), (2, 2, 0)),
    "Y_GAUGE": ((F(17, 20), F(9, 4), 8), (F(1, 4), F(9, 4), 8), (F(9, 4), F(9, 4), 0)),
    "Y_SELF": ((F(9, 2), F(3, 2), 1), (F(3, 2), F(9, 2), 1), (3, 3, F(5, 2))),
}
MSSM = {
    "b": (F(33, 5), 1, -3),
    "B": ((F(199, 25), F(27, 5), F(88, 5)),
          (F(9, 5), 25, 24), (F(11, 5), 9, 14)),
    "C": ((F(26, 5), F(14, 5), F(18, 5)), (6, 6, 2), (4, 4, 0)),
    "Y_GAUGE": ((F(13, 15), 3, F(16, 3)), (F(7, 15), 3, F(16, 3)), (F(9, 5), 3, 0)),
    "Y_SELF": ((6, 1, 0), (1, 6, 1), (0, 3, 4)),
}


def solve(start, stop, state, data, rtol):
    coeff = {key: np.array(value, dtype=float) for key, value in data.items()}

    def derivative(_, z):
        inverse, yukawa = z[:3], z[3:]
        alpha, squares = 1/inverse, yukawa**2
        dg = (-coeff["b"]/(2*pi) - (coeff["B"] @ alpha)/(8*pi**2)
              + (coeff["C"] @ squares)/(32*pi**3))
        dy = yukawa*(coeff["Y_SELF"] @ squares - 4*pi*(coeff["Y_GAUGE"] @ alpha))/(16*pi**2)
        return np.r_[dg, dy]

    result = solve_ivp(derivative, (log(start), log(stop)), state,
                       method="DOP853", dense_output=True, rtol=rtol, atol=rtol/100)
    if not result.success:
        raise RuntimeError(result.message)
    return result.sol


def shift_to_mssm(z, direction):
    # One-loop MSbar -> DRbar gauge conversion and tree Yukawa matching.
    cos_beta = 1/sqrt(1+TAN_BETA**2)
    sin_beta = TAN_BETA*cos_beta
    return np.r_[z[:3] - direction*np.array([0, 2, 3])/(12*pi),
                 z[3:] / np.array([sin_beta, cos_beta, cos_beta])**direction]


def low_obs(z):
    inverse = z[:3]
    return {"alpha_s": float(1/inverse[2]),
            "sin2_theta_w": float(inverse[1]/(inverse[1]+5*inverse[0]/3)),
            "alpha_em_inverse": float(inverse[1]+5*inverse[0]/3)}


def run(rtol=2e-11):
    initial = np.r_[3/5*(1-SIN2_W)*ALPHA_EM_INV, SIN2_W*ALPHA_EM_INV, 1/ALPHA_S, Y_MZ]
    sm_up = solve(MZ, MSUSY, initial, SM, rtol)
    susy_initial = shift_to_mssm(sm_up(log(MSUSY)), 1)
    mssm_up = solve(MSUSY, M_STRING_REFERENCE, susy_initial, MSSM, rtol)
    t12 = brentq(lambda t: mssm_up(t)[0]-mssm_up(t)[1], log(MSUSY), log(M_STRING_REFERENCE))

    def downward(t_high, unified_inverse=None):
        state = mssm_up(t_high).copy()
        if unified_inverse is not None:
            state[:3] = unified_inverse
        high = solve(np.exp(t_high), MSUSY, state, MSSM, rtol)
        low = solve(MSUSY, MZ, shift_to_mssm(high(log(MSUSY)), -1), SM, rtol)
        return low_obs(low(log(MZ)))

    sample = []
    for t in np.linspace(log(MZ), log(M_STRING_REFERENCE), 160):
        curve = sm_up if t < log(MSUSY) else mssm_up
        sample.append([float(np.exp(t)), *curve(t)[:3].tolist()])
    points = {}
    for name, t in (("alpha1_alpha2_crossing", t12), ("string_scale_reference", log(M_STRING_REFERENCE))):
        inverse = mssm_up(t)[:3]
        points[name] = {
            "scale_GeV": float(np.exp(t)), "alpha_inverse_unadjusted": inverse.tolist(),
            "alpha_inverse_1_minus_2": float(inverse[0]-inverse[1]),
            "alpha_inverse_3_minus_1": float(inverse[2]-inverse[0]),
            "inverse_threshold_needed_relative_alpha1": (inverse[0]-inverse).tolist(),
            "mZ_from_forced_three_way_equality_at_alpha1": downward(t, inverse[0]),
        }
    roundtrip = downward(log(M_STRING_REFERENCE))
    return {"inputs": low_obs(initial), "points": points, "roundtrip": roundtrip,
            "curve_GeV_invalpha": sample,
            "roundtrip_max_abs": max(abs(roundtrip[k]-v) for k, v in low_obs(initial).items()),
            "mZ_GeV": MZ, "common_SUSY_threshold_GeV": MSUSY, "tan_beta": TAN_BETA,
            "third_family_Y_MZ": Y_MZ,
            "coefficients_exact": {
                name: {k: np.asarray(v, dtype=object).astype(str).tolist() for k, v in theory.items()}
                for name, theory in (("SM", SM), ("MSSM", MSSM))
            },
            "matched_compactification_thresholds": None}
