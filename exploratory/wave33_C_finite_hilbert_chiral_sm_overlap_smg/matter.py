"""Exact charges and curvature, and dimension-six single-channel matching."""

from fractions import Fraction as F
from math import pi, sqrt


# All left-handed. Columns are color dimension, weak dimension, 6Y, 3(B-L),
# 3B, L. The superscript c denotes a left-handed conjugate.
SM = {
    "Q": (3, 2, 1, 1, 1, 0),
    "u_c": (3, 1, -4, -1, -1, 0),
    "d_c": (3, 1, 2, -1, -1, 0),
    "L": (1, 2, -3, -3, 0, 1),
    "e_c": (1, 1, 6, 3, 0, -1),
    "nu_c": (1, 1, 0, 3, 0, -1),
}
HIGGS = {"H": (3, 0, 0, 0), "H_dag": (-3, 0, 0, 0)}
OPERATORS = {
    "QQQL": ("Q", "Q", "Q", "L"),
    "u_cu_cd_ce_c": ("u_c", "u_c", "d_c", "e_c"),
    "up_Yukawa": ("Q", "H", "u_c"),
    "down_Yukawa": ("Q", "H_dag", "d_c"),
    "charged_lepton_Yukawa": ("L", "H_dag", "e_c"),
    "Dirac_neutrino_Yukawa": ("L", "H", "nu_c"),
    "singlet_Majorana": ("nu_c", "nu_c"),
    "Weinberg": ("L", "H", "L", "H"),
}


def xcharge(y, b):
    return (5*b - 2*y)//3


def curved_coframe():
    """An algebraic curvature tensor realized by a torsion-free metric jet."""
    # Pair order 01,02,03,12,13,23. This acts on orthonormal 2-forms.
    vectors = [(1, 0, 0, 0, 0, 1), (0, 1, 0, 0, -1, 0)]
    a, b = vectors
    curvature = [[x*u-y*v for u, v in zip(a, b)] for x, y in zip(a, b)]
    wedge = [(0, 5, 1), (1, 4, -1), (2, 3, 1)]
    bianchi = sum(s*curvature[i][j] for i, j, s in wedge)
    assert bianchi == 0
    pontryagin = -4 * sum(s*row[i]*row[j] for row in curvature for i, j, s in wedge)
    assert pontryagin != 0
    return {"pair_basis": ["01", "02", "03", "12", "13", "23"],
            "R": curvature, "bianchi_residual_exact": bianchi,
            "trace_R_wedge_R_coefficient_exact": pontryagin}


def anomaly_and_symmetry():
    geo = curved_coframe()
    values = {}
    for include_nu in (False, True):
        rows = list(SM.values()) if include_nu else list(SM.values())[:-1]
        y1 = sum(3*c*w*y for c, w, y, _, _, _ in rows)
        b1 = sum(3*c*w*b for c, w, _, b, _, _ in rows)
        count = sum(3*c*w for c, w, *_ in rows)
        assert all((5*b-2*y) % 3 == 0 and xcharge(y,b) % 4 == 1 for _, _, y,b,_,_ in rows)
        values["with_3nu_R" if include_nu else "without_nu_R"] = {
            "left_Weyl_count": count,
            "tr_6Y": y1,
            "tr_6Y_cubed": sum(3*c*w*y**3 for c, w, y, _, _, _ in rows),
            "SU3sq_6Y_twice_Dynkin": sum(3*w*y for c, w, y, _, _, _ in rows if c == 3),
            "SU2sq_6Y_twice_Dynkin": sum(3*c*y for c, w, y, _, _, _ in rows if w == 2),
            "SU3_cubic_fundamental_units": 3*(2-1-1),
            "SU2_Witten_fundamental_count": sum(3*c for c, w, *_ in rows if w == 2),
            "tr_3BminusL": b1,
            "tr_3BminusL_cubed": sum(3*c*w*b**3 for c, w, _, b, _, _ in rows),
            "tr_6Y_squared_times_3BminusL": sum(3*c*w*y*y*b for c, w, y, b, _, _ in rows),
            "tr_6Y_times_3BminusL_squared": sum(3*c*w*y*b*b for c, w, y, b, _, _ in rows),
            "Dai_Freed_Spin_Z4_mod16_LH_plus_one": count % 16,
            "mixed_Y_curvature_trace_probe": str(F(y1, 6)*geo["trace_R_wedge_R_coefficient_exact"]),
            "mixed_BminusL_curvature_trace_probe": str(F(b1, 3)*geo["trace_R_wedge_R_coefficient_exact"]),
            "Q_only_mixed_Y_curvature_nonzero_control": 3*geo["trace_R_wedge_R_coefficient_exact"],
            "tr_L": sum(3*c*w*l for c, w, _, _, _, l in rows),
            "tr_L_cubed": sum(3*c*w*l**3 for c, w, _, _, _, l in rows),
            "tr_6Y_squared_times_L": sum(3*c*w*y*y*l for c, w, y, _, _, l in rows),
            "tr_6Y_times_L_squared": sum(3*c*w*y*l*l for c, w, y, _, _, l in rows),
            "weak_instanton_delta_L": sum(3*c*l for c, w, _, _, _, l in rows if w == 2),
        }
    lookup = {k: v[2:] for k, v in SM.items()} | HIGGS
    charges = {}
    for name, fields in OPERATORS.items():
        y, b, b_only, lepton = [sum(parts) for parts in zip(*(lookup[name] for name in fields))]
        charges[name] = {"6Y": y, "3BminusL": b, "X_mod4": xcharge(y,b) % 4,
                         "3B_mod9": b_only % 9, "L_mod3": lepton % 3}
    return {"curved_coframe_probe": geo, "multiplets": {k:list(v) for k,v in SM.items()},
            "anomalies": values, "operator_charges": charges}


def proton():
    # Yoo et al. Table VIII gives the continuum pi+ LL W0 at q^2=0.
    # Isospin gives pi0 / sqrt(2). Parity gives equal RR magnitude.
    # Super-K inputs are taken at the requested version and confidence level.
    mp = F("0.93827208816")
    mpi = F("0.1349768")
    tau_year = F("2.4e34")
    hbar = F("6.582119569e-25")
    seconds_year = 31557600
    charged_w0 = F("0.151")
    w_pi0_sq = charged_w0**2 / 2
    k_over_invpi = mp/32 * (1-(mpi/mp)**2)**2
    max_width = float(hbar/(tau_year*seconds_year))
    max_coeff = sqrt(max_width / (float(k_over_invpi*w_pi0_sq)/pi))
    bound = 1/sqrt(max_coeff)
    errors = [0.014, 0.008, 0.026]
    error_quad = sqrt(sum(e*e for e in errors))
    return {
        "W0_nominal_one_combined_error_Lambda_sensitivity_GeV": [
            bound*sqrt(1-error_quad/float(charged_w0)),
            bound*sqrt(1+error_quad/float(charged_w0)),
        ],
        "tau_partial_limit_yr": str(tau_year),
        "confidence_percent": 90,
        "mp_GeV": str(mp),
        "mpi0_GeV": str(mpi),
        "hbar_GeV_s": str(hbar),
        "year_s": seconds_year,
        "gamma_max_GeV": max_width,
        "pi_charged_LL_W0_GeV2": str(charged_w0),
        "pi_charged_LL_W0_errors_GeV2": ["0.014", "0.008", "0.026"],
        "pi0_RR_and_LL_W0_squared_GeV4": str(w_pi0_sq),
        "K_times_pi_GeV_exact": str(k_over_invpi),
        "conditional_single_coefficient_max_GeV_minus2": max_coeff,
        "conditional_Lambda_min_GeV_at_unit_matched_coefficient": bound,
        "conditional_Lambda_min_GeV_single_operator": {
            str(c): bound*sqrt(float(c)) for c in (F(1), F(1,100), F(1,10000))
        },
        "conditional_inverse_cutoff_max_m_at_unit_matched_coefficient": 1.973269804e-16 / bound,
        "bound_formula": "Lambda > [K * tau_seconds / hbar * sum_chirality(abs(sum_i(W_i*c_i))^2)]^(1/4)",
        "matching_assumption": "c_i includes running, flavor and mixing at MSbar 2 GeV; no rate inferred without matching",
    }
