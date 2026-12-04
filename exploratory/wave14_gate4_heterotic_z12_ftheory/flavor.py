"""Wilson selection rules and exact full-rank EFT controls."""
from math import asin, degrees, pi, sqrt

import sympy as sp

from spectrum import K, ORDER, WILSON

OPERATORS = {
    "up": ("Q", "u", "Hu"), "down": ("Q", "d", "Hd"), "lepton": ("L", "e", "Hd"),
    "weinberg": ("L", "Hu", "L", "Hu"),
    "qqql": ("Q", "Q", "Q", "L"), "uude": ("u", "u", "d", "e"),
    "lhu": ("L", "Hu"), "lle": ("L", "L", "e"), "lqd": ("L", "Q", "d"),
    "udd": ("u", "d", "d"),
}


def operator_checks():
    # q = 6Y; Wilson phases are k*q mod 12. An invariant state's cover
    # character is conjugate to its Wilson character.
    hypercharge6 = {"Q": 1, "u": -4, "e": 6, "d": 2, "L": -3, "Hd": -3, "Hu": 3}
    z4r = {field: int(field not in ("Hd", "Hu")) for field in hypercharge6}
    return {
        op: {"hypercharge6": sum(hypercharge6[f] for f in fields),
             "wilson_total": sum(K*WILSON[f] for f in fields) % ORDER,
             "cover_total": -sum(K*WILSON[f] for f in fields) % ORDER,
             "matter_parity_allows": sum(z4r[f] for f in fields) % 2 == 0,
             "example_z4r_superpotential_allows": sum(z4r[f] for f in fields) % 4 == 2}
        for op, fields in OPERATORS.items()
    }


def visible_anomalies():
    # Color and weak dimensions, six times hypercharge, full multiplicity.
    fields = [(3, 2, 1, 3), (3, 1, -4, 3), (3, 1, 2, 3), (1, 2, -3, 4),
              (1, 1, 6, 3), (1, 2, 3, 1)]
    return {
        "su3_cubic": 3*(2-1-1),
        "twice_su3_sq_y6": sum(w*y*n for c, w, y, n in fields if c == 3),
        "twice_su2_sq_y6": sum(c*y*n for c, w, y, n in fields if w == 2),
        "y6_cubic": sum(c*w*n*y**3 for c, w, y, n in fields),
        "grav_sq_y6": sum(c*w*n*y for c, w, y, n in fields),
        "su2_witten_mod2": sum(c*n for c, w, y, n in fields if w == 2) % 2,
    }


def rotation(i, j, half_angle_tangent):
    t = half_angle_tangent
    c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
    result = sp.eye(3)
    result[i, i] = result[j, j] = c
    result[i, j], result[j, i] = s, -s
    return result


def mixing(t12, t23, t13):
    return rotation(1, 2, t23) * rotation(0, 2, t13) * rotation(0, 1, t12)


def angles(matrix):
    s13 = abs(float(matrix[0, 2]))
    c13 = (1-s13**2)**0.5
    return [degrees(asin(s)) for s in (abs(float(matrix[0, 1]))/c13,
                                      abs(float(matrix[1, 2]))/c13, s13)]


def proton_bounds():
    years = {"e_pi0": 24*10**33, "mu_pi0": 16*10**33}
    # Massless positron, Yoo et al. Eq. (2); sqrt is the bound on |sum C_i W_i|.
    mp, mpi = 0.938272, 0.134977
    hbar_gev_s = 6.582119569e-25
    phase_space_gev = mp/(32*pi) * (1-(mpi/mp)**2)**2
    amplitude = sqrt(hbar_gev_s/(years["e_pi0"]*31557600*phase_space_gev))
    # One operator: continuum (ud)_L d_L charged-pion value related by isospin.
    form_factor = 0.151/sqrt(2)
    return {"superk_90pct_limit_yr": years, "e_pi0_amplitude_upper": amplitude,
            "example_form_factor_GeV2": form_factor,
            "single_operator_abs_C6_upper_GeV_minus2": amplitude/form_factor,
            "single_operator_unit_coupling_scale_lower_GeV": sqrt(form_factor/amplitude),
            "compactification_proton_lifetime_yr": None}


def flavor_control():
    q = sp.Rational
    ckm = mixing(q(4, 35), q(1, 49), q(1, 550))
    pmns = mixing(q(3, 10), q(9, 20), q(3, 40))
    epsilon = q(1, 5)
    powers = {"up": (8, 4, 0), "down": (6, 4, 2), "lepton": (7, 4, 2), "weinberg": (3, 1, 0)}
    diagonals = {k: sp.diag(*(epsilon**n for n in exponents)) for k, exponents in powers.items()}
    textures = diagonals | {"down": ckm * diagonals["down"],
                            "weinberg": pmns * diagonals["weinberg"] * pmns.T}
    rank_one = sp.ones(3)
    return {
        "status": "EFT control; parameters chosen by hand",
        "operators": operator_checks(),
        "visible_anomalies": visible_anomalies(),
        "epsilon": str(epsilon),
        "hierarchy_by_power": powers,
        "textures": {k: [[str(x) for x in row] for row in m.tolist()] for k, m in textures.items()},
        "determinants": {k: str(m.det()) for k, m in textures.items()},
        "rank": {k: m.rank() for k, m in textures.items()},
        "same_allowed_pattern_can_have_rank_one": rank_one.rank(),
        "CKM_angles_degrees_12_23_13": angles(ckm),
        "PMNS_angles_degrees_12_23_13": angles(pmns),
        "compactification_yukawas": None,
        "dim5_status": "Both standard baryon-violating operators pass Wilson line and matter parity",
        "proton": proton_bounds(),
    }
