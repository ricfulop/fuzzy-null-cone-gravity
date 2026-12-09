"""W48-XDESERT probe P2: independent Boltzmann networks for W47's two leptogenesis options.

Option N1: Dirac leptogenesis (neutrinogenesis) from heavy scalar doublets Phi_1, Phi_2
           with Yukawas y_nu L-bar Phi~ nu_R and y_u Q-bar Phi~ u_R.
Option N2: thermal N_1 leptogenesis in the Type-I seesaw with a Casas-Ibarra Yukawa matrix.

Written from the literature (Dick-Lindner-Ratz-Wright hep-ph/9907562; Murayama-Pierce
hep-ph/0206177; Buchmuller-Di Bari-Plumacher hep-ph/0401240; Davidson-Ibarra hep-ph/0202239;
Covi-Roulet-Vissani hep-ph/9605319). Nothing is imported from the Wave 47 lane: its benchmark
numbers are hard-coded in w47_benchmark_constants() with file:line provenance.

Every network function takes variant in {"standard", "w47"}:
  "standard" = literature normalisation (Maxwell-Boltzmann Y_eq with the true internal d.o.f.,
               source eps*D*(Y - Y_eq), BDP Delta L = 2 coefficient, gauge annihilation from the
               seagull/t/u/s-channel factorisation, nu_R production in the one coupled flavour).
  "w47"      = the same network with W47's factors switched in where they differ.

Conventions: z = M_1 / T; Y = n / s; eta_B = (s_0 / n_gamma_0) * Y_B with Y_B = (28/79) Y_{B-L}.
All public functions return JSON-safe dicts (float, int, bool, str, list, None).
Standard library + numpy + scipy only; deterministic, single-threaded, no I/O, no printing.
"""
from __future__ import annotations

import math
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import k1 as _bessel_k1
from scipy.special import kn as _bessel_kn
from scipy.special import kve as _bessel_kve

PI = math.pi
ZETA3 = 1.2020569031595942
VARIANTS = ("standard", "w47")

ETA_TARGET = 6.12e-10
ETA_WINDOW = (6.08e-10, 6.16e-10)
DNEFF_MAX = 0.17

# ---------------------------------------------------------------------------------------------
# Probe grids (design_gate.json probes.P2a_N1_boltzmann and probes.P2b_N2_boltzmann)
# ---------------------------------------------------------------------------------------------
P2A_GRID = {
    "y_nu1": [float(v) for v in np.geomspace(1e-3, 3e-2, 10)],
    "y_u1": [float(v) for v in np.geomspace(1e-2, 0.15, 10)],
    "M1": [3e11, 1e12, 3e12],
    "r21": [2.0, 3.0, 10.0],
}
P2B_GRID = {
    "M1": [float(v) for v in np.geomspace(5e10, 2e12, 8)],
    "m_lightest": [0.001, 0.002, 0.005],
    "z13_re": [0.2, 0.5, 0.8],
    "z13_im": [float(v) for v in np.linspace(-0.5, 0.5, 21)],
    "z12_im": [0.0, 0.1, 0.3],
}


def w47_benchmark_constants() -> dict:
    """Every Wave 47 number this module hard-codes, with provenance (W47 = the
    exploratory/wave47_desert_complete_stability_unification_neutrinos lane)."""
    return {
        # --- physical constants used by W47 ---
        "MP_reduced_GeV": 2.43536e18,          # pillar_c2.py:27 (MP)
        "v_EW_GeV": 246.22,                    # pillar_c2.py:28 (V_EW)
        "s0_over_ngamma0": 7.0394,             # pillar_c2.py:29 (S0_OVER_NGAMMA0)
        "C_sph": 28.0 / 79.0,                  # pillar_c2.py:30 (C_SPHAL)
        "gstar": 171.75,                       # pillar_c2.py:37-38 (GSTAR_N1, GSTAR_N2)
        "eta_target": 6.12e-10,                # pillar_c2.py:31
        "eta_window": [6.08e-10, 6.16e-10],    # pillar_c2.py:32-33
        "dNeff_max": 0.17,                     # pillar_c2.py:34
        # --- N1 benchmark ---
        "N1_M1_GeV": 1.0e12,                   # pillar_c2.py:224; results.json C2.option_N1_unbroken_Z3lep_dirac.benchmark.M_Phi1_GeV
        "N1_M2_GeV": 3.0e12,                   # pillar_c2.py:224; ...benchmark.M_Phi2_GeV
        "N1_y_nu1": 0.005,                     # pillar_c2.py:225; ...benchmark.y_nu1
        "N1_y_u1": 0.040,                      # pillar_c2.py:225; ...benchmark.y_u1
        "N1_y_nu2": 0.080,                     # pillar_c2.py:225; ...benchmark.y_nu2
        "N1_y_u2": 0.080,                      # pillar_c2.py:225; ...benchmark.y_u2
        "N1_g2_M1": 0.5808,                    # report.md:72 (C1a-N1 running g_2 at M_Phi1, passed by reproduce.py:52-54)
        "N1_gY_M1": 0.4186,                    # report.md:72 (C1a-N1 running g_Y at M_Phi1)
        "N1_g2_M1_default_arg": 0.562,         # pillar_c2.py:643 default only (not used by reproduce.py)
        "N1_gY_M1_default_arg": 0.434,         # pillar_c2.py:643 default only
        "N1_sin_delta_star": 0.2025303466,     # results.json C2.option_N1_unbroken_Z3lep_dirac.benchmark.sin_delta
        "N1_eta_B": 6.1200000021e-10,          # ...benchmark.eta_B
        "N1_K_decay": 53.865865222,            # ...benchmark.K_decay
        "N1_B_nu": 0.0051813471503,            # ...benchmark.B_nu
        "N1_eps_nu": 8.0166729419e-07,         # ...benchmark.eps_nu
        "N1_Y_Delta_nuR": 2.4529282131e-10,    # ...benchmark.Y_Delta_nuR_final
        "N1_nuR_therm_fraction": 0.35647549261,  # ...benchmark.nu_R_thermalization_fraction
        "N1_Delta_Neff": 0.0265766288,         # ...benchmark.Delta_Neff_integrated
        "N1_Delta_Neff_cap_g171": 0.07455387355,  # ...benchmark.Delta_Neff_full_thermal_cap_g171
        "N1_z_range": [0.1, 35.0],             # pillar_c2.py:141
        # --- N2 benchmark ---
        "N2_M_R_GeV": [2.0e11, 8.0e11, 3.0e12],  # pillar_c2.py:602; results.json C2.option_N2_broken_Z3lep_flavon_seesaw.thermal_leptogenesis_benchmark.M_R_GeV
        "N2_m_lightest_eV": 0.002,             # pillar_c2.py:603
        "N2_dm21_sq_eV2": 7.42e-5,             # pillar_c2.py:493
        "N2_dm31_sq_eV2": 2.51e-3,             # pillar_c2.py:494
        "N2_theta12_deg": 33.41,               # pillar_c2.py:461
        "N2_theta23_deg": 49.0,                # pillar_c2.py:462
        "N2_theta13_deg": 8.54,                # pillar_c2.py:463
        "N2_delta_cp_deg": 197.0,              # pillar_c2.py:464
        "N2_z12_re": 0.35,                     # pillar_c2.py:500
        "N2_z12_im": 0.10,                     # pillar_c2.py:607; ...casas_ibarra_z12_im
        "N2_z13_re": 0.50,                     # pillar_c2.py:607; ...casas_ibarra_z13_re
        "N2_z13_im_star": -0.080310688623,     # ...thermal_leptogenesis_benchmark.casas_ibarra_z13_im
        "N2_z13_im_bracket": [-0.35, -0.01],   # pillar_c2.py:610
        "N2_eta_B": 6.12e-10,                  # ...thermal_leptogenesis_benchmark.eta_B
        "N2_K_1": 9.6413598701,                # ...K_1
        "N2_eps_N1": -5.5463361538e-06,        # ...eps_N1
        "N2_Tr_YdagY": 0.0042403951194,        # ...Tr_Ynu_dag_Ynu
        "N2_m_tilde_1_eV": 0.01308906528,      # ...m_tilde_1_eV
        "N2_seesaw_err": 2.1033701579e-16,     # ...seesaw_matrix_rel_err
        "N2_Y_BminusL": 2.4529282122e-10,      # ...Y_BminusL_final
        "N2_z_range": [0.1, 40.0],             # pillar_c2.py:562
    }


_W = w47_benchmark_constants()
MP_RED = _W["MP_reduced_GeV"]
V_EW = _W["v_EW_GeV"]
C_SPH = _W["C_sph"]
GSTAR = _W["gstar"]
GSTAR_S0 = 3.9091  # entropy d.o.f. today (photons + 3 nu at T_nu = (4/11)^(1/3) T)


def _s0_over_ngamma(variant: str) -> float:
    if variant == "w47":
        return _W["s0_over_ngamma0"]
    # s / n_gamma = (2 pi^2 / 45) g_*S T^3 / (2 zeta(3) T^3 / pi^2) = pi^4 g_*S / (45 zeta(3))
    return PI ** 4 * GSTAR_S0 / (45.0 * ZETA3)


def _check_variant(variant: str) -> None:
    if variant not in VARIANTS:
        raise ValueError("variant must be 'standard' or 'w47'")


def _f(x) -> float | None:
    """JSON-safe float: Python float, or None for NaN/inf/None."""
    if x is None:
        return None
    xf = float(x)
    return xf if math.isfinite(xf) else None


def _rel(a, b) -> float | None:
    if a is None or b is None or b == 0.0:
        return None
    return _f(abs(a / b - 1.0))


def _k1_over_k2(z: float) -> float:
    return float(_bessel_kve(1, z) / _bessel_kve(2, z))


def _y_eq_shape(z: float) -> float:
    """(1/2) z^2 K_2(z): equals 1 at z -> 0, so Y_eq(z) = Y_eq(0) * shape(z)."""
    return 0.5 * z * z * float(_bessel_kn(2, z))


def _hubble_M1(M1: float, gstar: float) -> float:
    """H(T = M1) = sqrt(pi^2 g_* / 90) M1^2 / M_P(reduced)  (BDP Eq. 3 in reduced-Planck form)."""
    return math.sqrt(PI * PI * gstar / 90.0) * M1 * M1 / MP_RED


def _entropy_M1(M1: float, gstar: float) -> float:
    return (2.0 * PI * PI / 45.0) * gstar * M1 ** 3


# =============================================================================================
# Gauge annihilation Phi Phi-bar -> SM for an SU(2) doublet with Y = 1/2
# =============================================================================================
# Reaction density (Luty; Giudice et al.; BDP App. B conventions):
#   gamma_A(z) / M^4 = (1 / (64 pi^4 z)) Int_4^inf dx sigma_hat(x) sqrt(x) K_1(z sqrt(x)),
#   sigma_hat(s) = (1 / (8 pi s)) Int dt Sum|M|^2 (all initial and final internal d.o.f.),
# entering dY_Sigma/dz = -(2 gamma_A / (s H z)) [ (Y_Sigma / Y_Sigma^eq)^2 - 1 ].

# Standard field content of the W47 bath below M_Phi1 (pillar_c2.py:37): SM + S + a + 2Q + 2D.
# Weyl-doublet count N_D (complex scalar weighted 1/2) and Sum_f Y_f^2 (Weyl, colour-multiplied,
# complex scalar weighted 1/2): SM 3 generations (12; 10), Higgs (0.5; 0.25),
# vector-like 2Q (12; 2/3), 2D (0; 4/3).
_N_DOUBLET = 12.0 + 0.5 + 12.0
_SUM_Y2 = 10.0 + 0.25 + 2.0 / 3.0 + 4.0 / 3.0


def _sigma_hat_standard(x: np.ndarray, g2: float, gY: float) -> np.ndarray:
    """Reduced cross section for Phi Phi-bar -> VV, f f-bar, H H-bar (massless final states).

    Gauge-boson pairs: Sum|M|^2 = [S_sym + S_anti (t - u)^2 / s^2] * F_sQED(t, u), the colour
    factorisation that reproduces the squark result (7/48 + 3 (u-t)^2 / (16 s^2)) for SU(3)
    triplets. For the doublet: S_sym(WW) = 3/8 g2^4, S_anti(WW) = 3/4 g2^4, BB = 1/8 gY^4,
    WB = 3/8 g2^2 gY^2; F_sQED = 8 B(t, u) is the scalar-QED |M|^2 / e^4.
    Fermion and Higgs pairs via s-channel W/B: beta^3 [g2^4 (3/4) N_D + gY^4 (1/2) Sum Y^2] / (12 pi).
    Threshold check: sigma_hat -> beta (3 g2^4 + 6 g2^2 gY^2 + gY^4) / (16 pi), i.e.
    Sum_init sigma v = (3 g2^4 + 6 g2^2 gY^2 + gY^4) / (64 pi M^2), the scalar-doublet s-wave of
    Cirelli-Fornengo-Strumia hep-ph/0512090 (n = 2, Y = 1/2).
    """
    x = np.asarray(x, dtype=float)
    beta = np.sqrt(np.clip(1.0 - 4.0 / x, 0.0, 1.0))
    ib0, ib2 = _b_integrals(beta)
    g24, gY4, g2gY = g2 ** 4, gY ** 4, g2 * g2 * gY * gY
    bracket = (0.5 * g24) * (0.375 * ib0 + 0.75 * beta * beta * ib2) + (gY4 / 16.0) * ib0 + 0.375 * g2gY * ib0
    s_vv = (beta / (16.0 * PI)) * 8.0 * bracket
    s_ff = beta ** 3 * (g24 * 0.75 * _N_DOUBLET + gY4 * 0.5 * _SUM_Y2) / (12.0 * PI)
    return s_vv + s_ff


_GL_C_NODES, _GL_C_WEIGHTS = np.polynomial.legendre.leggauss(24)


def _b_integrals(beta: np.ndarray):
    """I0 = Int_{-1}^{1} dc B(c), I2 = Int dc c^2 B(c), with
    B = 1 - (1-b^2)[1/(1-bc) + 1/(1+bc)] + ((1-b^2)^2/2)[1/(1-bc)^2 + 1/(1+bc)^2] + (1-b^2)^2/(1-b^2c^2)."""
    beta = np.asarray(beta, dtype=float)
    i0 = np.empty_like(beta)
    i2 = np.empty_like(beta)
    small = beta < 0.05
    big = ~small
    if np.any(big):
        b = beta[big]
        om = 1.0 - b * b
        L = np.log((1.0 + b) / (1.0 - b)) if np.all(b < 1.0) else np.log((1.0 + b) / np.maximum(1.0 - b, 1e-300))
        i0[big] = 2.0 * (2.0 - b * b) - om * (1.0 + b * b) * L / b
        a1 = (L / b - 2.0) / (b * b)                                   # Int c^2/(1-b^2c^2)
        a2 = (2.0 * b / om - 2.0 * L + 2.0 * b) / (b ** 3)             # Int c^2/(1-bc)^2 (each)
        i2[big] = 2.0 / 3.0 - om * 2.0 * a1 + 0.5 * om * om * 2.0 * a2 + om * om * a1
    if np.any(small):
        b = beta[small][:, None]
        c = _GL_C_NODES[None, :]
        om = 1.0 - b * b
        B = (1.0 - om * (1.0 / (1.0 - b * c) + 1.0 / (1.0 + b * c))
             + 0.5 * om * om * (1.0 / (1.0 - b * c) ** 2 + 1.0 / (1.0 + b * c) ** 2)
             + om * om / (1.0 - b * b * c * c))
        i0[small] = B @ _GL_C_WEIGHTS
        i2[small] = (B * c * c) @ _GL_C_WEIGHTS
    return i0, i2


def _sigma_hat_w47(x: np.ndarray, g2: float, gY: float) -> np.ndarray:
    """W47's reduced cross section, transcribed from pillar_c2.py:44-54 (variant "w47")."""
    x = np.asarray(x, dtype=float)
    beta = np.sqrt(np.clip(1.0 - 4.0 / x, 0.0, 1.0))
    c_gauge = (9.0 * g2 ** 4 + 6.0 * g2 * g2 * gY * gY + 3.0 * gY ** 4) / (16.0 * PI)
    c_ferm = (18.0 * 3.0 * g2 ** 4 + 18.0 * gY ** 4) / (48.0 * PI)
    with np.errstate(divide="ignore", invalid="ignore"):
        L = np.log((1.0 + beta) / (1.0 - beta))
    t_gauge = c_gauge * (beta * (1.0 + 4.0 / x) - (4.0 / x) * (1.0 - 2.0 / x) * L)
    out = t_gauge + c_ferm * beta ** 3
    return np.where(x > 4.0, out, 0.0)


_GL_W_NODES, _GL_W_WEIGHTS = np.polynomial.legendre.leggauss(64)


def _gamma_a_table(zs: np.ndarray, g2: float, gY: float, variant: str, w_max: float) -> np.ndarray:
    """gamma_A(z)/M^4 on a z grid. Substitution sqrt(x) = 2 + w^2/z (w in [0, w_max]) removes the
    threshold square root; K_1(z sqrt(x)) = K_1(2z + w^2). For "w47", w_max = sqrt(40) matches
    W47's u = w^2 in [0, 40] (pillar_c2.py:71)."""
    zs = np.asarray(zs, dtype=float)[:, None]
    w = 0.5 * w_max * (_GL_W_NODES + 1.0)[None, :]
    wt = 0.5 * w_max * _GL_W_WEIGHTS[None, :]
    sx = 2.0 + w * w / zs
    x = sx * sx
    sig = (_sigma_hat_w47 if variant == "w47" else _sigma_hat_standard)(x.ravel(), g2, gY).reshape(x.shape)
    arg = zs * sx
    k1 = _bessel_kve(1, arg) * np.exp(-arg)
    integrand = (4.0 * w / zs) * x * k1 * sig      # dx = 2 sqrt(x) d(sqrt x) = 2 sqrt(x) (2w/z) dw
    return (integrand * wt).sum(axis=1) / (64.0 * PI ** 4 * zs[:, 0])


# =============================================================================================
# Option N1: Dirac leptogenesis network
# =============================================================================================
# W47 factors that differ from the standard network. variant="w47" switches all of them on;
# the override w47_factors=[...] switches on a subset on top of the chosen variant, for attribution.
N1_W47_FACTORS = (
    "Y_norm",        # pillar_c2.py:109-110  Y_Sigma(0) = 45/(pi^4 g*) (g=2), Y_1weyl = Y_Sigma(0)/4 (g=1/2)
    "src_half",      # pillar_c2.py:132      source 0.5 * eps_nu * D * (Y_Sigma - Y_eq)
    "nuR_3flavour",  # pillar_c2.py:111,136,155,157  nu_R back-reaction and Delta N_eff on 3 flavours
    "sigma_hat",     # pillar_c2.py:44-54    W47 reduced annihilation cross section
    "gamma_table",   # pillar_c2.py:59,71,121  geomspace(0.05,40,120) table, linear interpolation
    "gamma22",       # pillar_c2.py:128-131  W47 2->2 density and washout normalisation
)
N2_W47_FACTORS = (
    "Y_norm",        # pillar_c2.py:541  Y_N1(0) = 45/(2 pi^4 g*) (g = 1)
    "dL2_coef",      # pillar_c2.py:557  0.186 * sqrt(106.75/g*) * M1 M_P / v^4 * sum m^2 / z^2
)


def _factor_set(variant: str, extra, allowed) -> frozenset:
    base = set(allowed) if variant == "w47" else set()
    for name in (extra or ()):
        if name not in allowed:
            raise KeyError("unknown W47 factor: %s" % name)
        base.add(name)
    return frozenset(base)

def _n1_defaults() -> dict:
    return {
        "M1": _W["N1_M1_GeV"], "M2": _W["N1_M2_GeV"],
        "y_nu1": _W["N1_y_nu1"], "y_u1": _W["N1_y_u1"], "y_nu2": _W["N1_y_nu2"], "y_u2": _W["N1_y_u2"],
        "g2": _W["N1_g2_M1"], "gY": _W["N1_gY_M1"], "gstar": GSTAR,
        "annihilation": True, "scattering_22": True, "w47_factors": None,
        "z_start": _W["N1_z_range"][0], "z_end": _W["N1_z_range"][1],
        "method": "LSODA", "rtol": 1e-7, "atol": 1e-11,
    }


def _n1_eps_nu(p: dict, sin_delta: float) -> float:
    """CP asymmetry in the nu_R channel, normalised to Gamma(Phi_1) + Gamma(Phi_1-bar)
    (Dick et al. hep-ph/9907562 Eq. 8). Self-energy interference with the colour-3 quark loop:
    eps_nu = (3 / (8 pi)) Im(y_nu1* y_nu2 y_u1 y_u2*) / (|y_nu1|^2 + 3|y_u1|^2) * M1^2 / (M2^2 - M1^2),
    with Im(...) = y_nu1 y_nu2 y_u1 y_u2 sin(delta); eps_u = -eps_nu (CPT + unitarity).
    The nu-loop piece is real and cancels. Murayama-Pierce hep-ph/0206177 Eq. 5 is the same
    structure normalised to Gamma(Phi_1) alone (twice this value)."""
    y1n, y1u, y2n, y2u = p["y_nu1"], p["y_u1"], p["y_nu2"], p["y_u2"]
    M1, M2 = p["M1"], p["M2"]
    return ((3.0 / (8.0 * PI)) * y1n * y2n * y1u * y2u * sin_delta / (y1n * y1n + 3.0 * y1u * y1u)
            * M1 * M1 / (M2 * M2 - M1 * M1))


def _n1_solve(p: dict, variant: str) -> dict:
    """One solve of the N1 network with eps_nu stripped out (the asymmetry equation is linear in
    eps_nu and has no back-reaction on Y_Sigma or Y_nu). Returns the efficiency per unit eps."""
    M1, gstar = p["M1"], p["gstar"]
    H1 = _hubble_M1(M1, gstar)
    s1 = _entropy_M1(M1, gstar)
    hsz_M14 = H1 * s1 / M1 ** 4                   # (s H z) * z^4 / M1^4
    gam_tot = (M1 / (16.0 * PI)) * (p["y_nu1"] ** 2 + 3.0 * p["y_u1"] ** 2)  # width per doublet component
    K = gam_tot / H1
    Bnu = p["y_nu1"] ** 2 / (p["y_nu1"] ** 2 + 3.0 * p["y_u1"] ** 2)
    yy = (p["y_nu1"] * p["y_u1"]) ** 2

    fs = _factor_set(variant, p["w47_factors"], N1_W47_FACTORS)
    if "Y_norm" in fs:
        y_sig0 = 45.0 / (PI ** 4 * gstar)        # pillar_c2.py:109 (g = 2 MB value; W47 comment says 4 dof)
        y_1w = 0.25 * y_sig0                      # pillar_c2.py:110 (g = 1/2 MB value)
    else:
        y_sig0 = 45.0 * 4.0 / (2.0 * PI ** 4 * gstar)   # MB, g = 4 (Phi + Phi-bar, 2 SU(2) components each)
        y_1w = 45.0 * 1.0 / (2.0 * PI ** 4 * gstar)     # MB, one Weyl d.o.f.
    c_src = 0.5 if "src_half" in fs else 1.0      # pillar_c2.py:132 vs eps normalised to Gamma + Gamma-bar
    # Delta_L(doublet) = -Delta_nu with g_L = 2 Weyl vs g_nu = 1: W_ID factor 1 + 1/2 = 1.5 (= pillar_c2.py:127)
    wid_fac = 1.5
    if "nuR_3flavour" in fs:
        nu_ref = 6.0 * y_1w                       # pillar_c2.py:111 (3 flavours x (nu + nu-bar))
        dneff_unit = 3.0 * (10.75 / gstar) ** (4.0 / 3.0)   # pillar_c2.py:157
    else:
        nu_ref = 2.0 * y_1w                       # the one coupled nu_R flavour, nu + nu-bar
        dneff_unit = 1.0 * (10.75 / gstar) ** (4.0 / 3.0)   # one nu_R flavour (nu + nu-bar)
    sig_kind = "w47" if "sigma_hat" in fs else "standard"
    lin_table = "gamma_table" in fs
    if lin_table:
        zs_tab = np.geomspace(0.05, 40.0, 120)    # pillar_c2.py:59
        ga_tab = _gamma_a_table(zs_tab, p["g2"], p["gY"], sig_kind, math.sqrt(40.0))
    else:
        zs_tab = np.geomspace(0.02, 60.0, 200)
        ga_tab = _gamma_a_table(zs_tab, p["g2"], p["gY"], sig_kind, 7.0)
        lzs_tab = np.log(zs_tab)
        lga_tab = np.log(np.maximum(ga_tab, 1e-300))
    g22_w47 = "gamma22" in fs

    if not p["annihilation"]:
        ga_tab = ga_tab * 0.0

    yref = y_1w
    e0 = y_sig0 / yref
    r_nu = nu_ref / yref

    def gamma_a(z: float) -> float:
        if not p["annihilation"]:
            return 0.0
        if lin_table:
            return float(np.interp(z, zs_tab, ga_tab)) if z <= 40.0 else 0.0   # pillar_c2.py:121
        return math.exp(float(np.interp(math.log(z), lzs_tab, lga_tab)))

    def gamma_22(z: float) -> float:
        """2 -> 2 Phi-mediated nu_R-number-changing scattering density / M1^4."""
        if not p["scattering_22"]:
            return 0.0
        if g22_w47:
            return (3.0 * yy / (64.0 * PI ** 5)) / (z ** 4 * (1.0 + z * z / 6.0) ** 2)   # pillar_c2.py:128-130
        # contact limit (T << M): s-channel L nu_R <-> Q u_R plus two t-type crossings,
        # Sum|M|^2 -> C s^2 with C M^4 = (6 + 2 + 2) y_nu^2 y_u^2 -> gamma = 1.5 C T^8 / pi^5;
        # high-T limit gamma -> (9/64) y^4 T^4 / pi^5; harmonic interpolation between the two.
        lo = 15.0 * yy / PI ** 5 * z ** -8
        return lo / (1.0 + (15.0 / (9.0 / 64.0)) * z ** -4)

    def rates(z: float):
        e = e0 * _y_eq_shape(z)
        D = K * z * _k1_over_k2(z)
        hsz = hsz_M14 / z ** 4                    # s H z / M1^4
        pA = gamma_a(z) / hsz / yref              # 2 gamma_A/(sHz) enters with factor 2 below
        p22 = gamma_22(z) / hsz / yref
        W_ID = 0.5 * Bnu * D * (e / 1.0) * wid_fac   # (1/2) B_nu D Y_Sigma^eq / Y_1weyl, Y in units of y_1w
        if g22_w47:
            W_22 = p22                            # pillar_c2.py:131 (no 1.5, no factor for conj.)
        else:
            W_22 = wid_fac * p22
        return e, D, pA, p22, W_ID + W_22

    def rhs(z, u):
        e, D, pA, p22, W = rates(z)
        u0, u1, u2 = u[0], u[1], u[2]
        ann = 2.0 * pA * ((u0 / e) ** 2 - 1.0) if e > 0.0 else 0.0
        return [-D * (u0 - e) - ann,
                c_src * D * (u0 - e) - W * u1,
                Bnu * D * (u0 - e * u2 / r_nu) + 2.0 * p22 * (1.0 - u2 / r_nu)]

    def jac(z, u):
        e, D, pA, p22, W = rates(z)
        j00 = -D - (4.0 * pA * u[0] / (e * e) if e > 0.0 else 0.0)
        return [[j00, 0.0, 0.0],
                [c_src * D, -W, 0.0],
                [Bnu * D, 0.0, -Bnu * D * e / r_nu - 2.0 * p22 / r_nu]]

    z0, z1 = p["z_start"], p["z_end"]
    u_init = [e0 * _y_eq_shape(z0), 0.0, 0.0]
    sol = solve_ivp(rhs, (z0, z1), u_init, method=p["method"], jac=jac, rtol=p["rtol"],
                    atol=[p["atol"]] * 3)
    if not sol.success:
        return {"ok": False, "message": str(sol.message)}
    u1f = float(sol.y[1, -1])
    u2f = float(sol.y[2, -1])
    frac = min(1.0, max(0.0, u2f / r_nu))
    return {
        "ok": True,
        "K": K, "B_nu": Bnu,
        "Y_Delta_nuR_per_eps": u1f * yref,
        "nu_R_fraction": frac,
        "Delta_Neff": frac * dneff_unit,
        "Delta_Neff_full_thermal_cap": dneff_unit,
        "n_rhs": int(sol.nfev),
    }


def _n1_params(overrides: dict) -> dict:
    p = _n1_defaults()
    for k, v in overrides.items():
        if k not in p:
            raise KeyError("unknown N1 override: %s" % k)
        p[k] = v
    return p


def _n1_assemble(core: dict, p: dict, sin_delta: float, variant: str) -> dict:
    eps = _n1_eps_nu(p, sin_delta)
    if not core.get("ok"):
        return {"ok": False, "message": core.get("message"), "sin_delta": _f(sin_delta), "eta_B": None}
    y_dnu = eps * core["Y_Delta_nuR_per_eps"]
    y_b = C_SPH * y_dnu
    eta = _s0_over_ngamma(variant) * y_b
    return {
        "ok": True, "variant": variant, "sin_delta": _f(sin_delta),
        "eps_nu": _f(eps), "eps_u": _f(-eps), "K_decay": _f(core["K"]), "B_nu": _f(core["B_nu"]),
        "Y_Delta_nuR_final": _f(y_dnu), "Y_B_final": _f(y_b), "eta_B": _f(eta),
        "nu_R_fraction": _f(core["nu_R_fraction"]), "Delta_Neff": _f(core["Delta_Neff"]),
        "Delta_Neff_full_thermal_cap": _f(core["Delta_Neff_full_thermal_cap"]),
        "rhs_evaluations": core["n_rhs"],
    }


def n1_eta(sin_delta: float, variant: str = "standard", **overrides) -> dict:
    """eta_B and Delta N_eff of Option N1 at one sin(delta). Overrides: M1, M2, y_nu1, y_u1, y_nu2,
    y_u2, g2, gY, gstar, annihilation (bool), scattering_22 (bool), w47_factors (subset of
    N1_W47_FACTORS switched on over the variant), z_start, z_end, method
    ("LSODA" default; "Radau" or "BDF" as stiff cross-checks), rtol, atol."""
    _check_variant(variant)
    p = _n1_params(overrides)
    core = _n1_solve(p, variant)
    return _n1_assemble(core, p, float(sin_delta), variant)


def _n1_root(core: dict, p: dict, variant: str):
    """brentq root of eta_B(sin_delta) = 6.12e-10 on [0.01, 0.99]. eta_B is exactly linear in
    sin_delta (eps_nu enters only the source), so one network solve serves every brentq step."""
    if not core.get("ok"):
        return None, None, None
    per_sd = _s0_over_ngamma(variant) * C_SPH * _n1_eps_nu(p, 1.0) * core["Y_Delta_nuR_per_eps"]
    lo, hi = 0.01 * per_sd - ETA_TARGET, 0.99 * per_sd - ETA_TARGET
    eta_lo, eta_hi = 0.01 * per_sd, 0.99 * per_sd
    if lo * hi > 0.0:
        return None, eta_lo, eta_hi
    root = brentq(lambda sd: sd * per_sd - ETA_TARGET, 0.01, 0.99, xtol=1e-14, rtol=1e-14)
    return float(root), eta_lo, eta_hi


def n1_benchmark(variant: str = "standard") -> dict:
    """Option N1 at W47's benchmark: eta_B at W47's sin_delta*, brentq root, Delta N_eff, pass flag."""
    _check_variant(variant)
    p = _n1_params({})
    t0 = time.perf_counter()
    core = _n1_solve(p, variant)
    t_solve = time.perf_counter() - t0
    at_star = _n1_assemble(core, p, _W["N1_sin_delta_star"], variant)
    root, eta_lo, eta_hi = _n1_root(core, p, variant)
    dneff = at_star.get("Delta_Neff")
    passes = bool(root is not None and dneff is not None and dneff <= DNEFF_MAX)
    return {
        "variant": variant,
        "params": {k: (v if isinstance(v, (bool, str)) or v is None else (list(v) if isinstance(v, (list, tuple)) else _f(v))) for k, v in p.items()},
        "at_w47_sin_delta_star": at_star,
        "eta_B_at_sin_delta_0p01": _f(eta_lo), "eta_B_at_sin_delta_0p99": _f(eta_hi),
        "sin_delta_root": _f(root),
        "Delta_Neff_at_root": _f(dneff) if root is not None else None,
        "Delta_Neff_at_sin_delta_star": _f(dneff),
        "passes_N1": passes,
        "w47_printed": {"eta_B": _W["N1_eta_B"], "Delta_Neff": _W["N1_Delta_Neff"],
                        "sin_delta_star": _W["N1_sin_delta_star"]},
        "rel_diff_eta_vs_w47": _rel(at_star.get("eta_B"), _W["N1_eta_B"]),
        "rel_diff_Delta_Neff_vs_w47": _rel(dneff, _W["N1_Delta_Neff"]),
        "solve_seconds": _f(t_solve),
    }


def n1_corridor_point(y_nu1: float, y_u1: float, M1: float, r21: float, variant: str = "standard") -> dict:
    """One P2A corridor point (M2 = r21 * M1; other parameters at W47's values)."""
    _check_variant(variant)
    p = _n1_params({"y_nu1": float(y_nu1), "y_u1": float(y_u1), "M1": float(M1), "M2": float(r21) * float(M1)})
    core = _n1_solve(p, variant)
    if not core.get("ok"):
        return {"ok": False, "y_nu1": _f(y_nu1), "y_u1": _f(y_u1), "M1": _f(M1), "r21": _f(r21),
                "eta_B_sd_0p01": None, "eta_B_sd_0p99": None, "sin_delta_root": None,
                "Delta_Neff": None, "viable": False, "message": core.get("message")}
    root, eta_lo, eta_hi = _n1_root(core, p, variant)
    dneff = core["Delta_Neff"]
    return {
        "ok": True, "variant": variant,
        "y_nu1": _f(y_nu1), "y_u1": _f(y_u1), "M1": _f(M1), "r21": _f(r21),
        "K_decay": _f(core["K"]), "B_nu": _f(core["B_nu"]),
        "eta_B_sd_0p01": _f(eta_lo), "eta_B_sd_0p99": _f(eta_hi),
        "sin_delta_root": _f(root),
        "Delta_Neff": _f(dneff),
        "Delta_Neff_evaluated_at": "root" if root is not None else "sin_delta_0p99",
        "viable": bool(root is not None and dneff <= DNEFF_MAX),
    }


# =============================================================================================
# Option N2: thermal N_1 leptogenesis with Casas-Ibarra
# =============================================================================================
def _n2_defaults() -> dict:
    MR = _W["N2_M_R_GeV"]
    return {
        "M1": MR[0], "M2": MR[1], "M3": MR[2], "m_lightest": _W["N2_m_lightest_eV"],
        "z12_re": _W["N2_z12_re"], "z12_im": _W["N2_z12_im"], "z13_re": _W["N2_z13_re"],
        "gstar": GSTAR, "dL2": True, "w47_factors": None,
        "z_start": _W["N2_z_range"][0], "z_end": _W["N2_z_range"][1],
        "method": "LSODA", "rtol": 1e-7, "atol": 1e-11,
    }


def _pmns() -> np.ndarray:
    """Standard PDG parametrisation U = R23 U13(delta) R12, no Majorana phases (W47 inputs)."""
    t12, t23, t13 = (math.radians(_W[k]) for k in ("N2_theta12_deg", "N2_theta23_deg", "N2_theta13_deg"))
    d = math.radians(_W["N2_delta_cp_deg"])
    c12, s12, c23, s23, c13, s13 = math.cos(t12), math.sin(t12), math.cos(t23), math.sin(t23), math.cos(t13), math.sin(t13)
    ed = complex(math.cos(d), math.sin(d))
    return np.array([
        [c12 * c13, s12 * c13, s13 / ed],
        [-s12 * c23 - c12 * s23 * s13 * ed, c12 * c23 - s12 * s23 * s13 * ed, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * ed, -c12 * s23 - s12 * c23 * s13 * ed, c23 * c13],
    ], dtype=complex)


def _crv_f(x: float) -> float:
    """Covi-Roulet-Vissani vertex + self-energy loop function, -> -3/(2 sqrt(x)) for x >> 1
    (Davidson-Ibarra Eq. 12-13 up to their overall sign convention)."""
    return math.sqrt(x) * (1.0 + 1.0 / (1.0 - x) - (1.0 + x) * math.log((1.0 + x) / x))


def _n2_flavour(p: dict, z13_im: float) -> dict:
    """Casas-Ibarra Y_nu, eps_1, K_1, Tr(Y^dag Y), seesaw rebuild error."""
    M = np.array([p["M1"], p["M2"], p["M3"]], dtype=float)
    ml = p["m_lightest"]
    m_eV = np.array([ml, math.sqrt(ml * ml + _W["N2_dm21_sq_eV2"]), math.sqrt(ml * ml + _W["N2_dm31_sq_eV2"])])
    m = m_eV * 1e-9
    U = _pmns()
    z12 = complex(p["z12_re"], p["z12_im"])
    z13 = complex(p["z13_re"], z13_im)
    c12, s12, c13, s13 = np.cos(z12), np.sin(z12), np.cos(z13), np.sin(z13)
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], dtype=complex)
    R13 = np.array([[c13, 0, s13], [0, 1, 0], [-s13, 0, c13]], dtype=complex)
    R = R13 @ R12
    orth_err = float(np.max(np.abs(R.T @ R - np.eye(3))))
    v = V_EW / math.sqrt(2.0)
    # Casas-Ibarra (hep-ph/0103065): m_D = Y v = i U* sqrt(m) R sqrt(M), m_nu = -m_D M^-1 m_D^T = U* m U^dag
    Y = (1j / v) * (U.conj() * np.sqrt(m)[None, :]) @ R @ np.diag(np.sqrt(M))
    m_rebuilt = -(v * v) * (Y @ np.diag(1.0 / M) @ Y.T)
    target = U.conj() @ np.diag(m) @ U.conj().T
    scale = float(np.max(np.abs(target)))
    err = float(np.max(np.abs(m_rebuilt - target))) / scale
    err_vs_UmUT = float(np.max(np.abs(m_rebuilt - U @ np.diag(m) @ U.T))) / scale
    Hm = Y.conj().T @ Y
    h11 = float(Hm[0, 0].real)
    eps = 0.0
    for j in (1, 2):
        eps += float(np.imag(Hm[0, j] ** 2)) * _crv_f((M[j] / M[0]) ** 2)
    eps /= 8.0 * PI * h11
    gam = h11 * M[0] / (8.0 * PI)
    K1 = gam / _hubble_M1(M[0], p["gstar"])
    m_tilde = h11 * v * v / M[0] * 1e9
    di_bound = 3.0 * M[0] * (m[2] - m[0]) / (8.0 * PI * v * v)    # Davidson-Ibarra Eq. 17
    return {
        "Y": Y, "m_eV": m_eV, "eps": eps, "K1": K1, "m_tilde_eV": m_tilde,
        "trace": float(np.trace(Hm).real), "seesaw_err": err, "seesaw_err_vs_U_m_UT": err_vs_UmUT,
        "R_orth_err": orth_err, "sum_m2_GeV2": float(np.sum(m * m)), "di_bound": di_bound,
        "max_abs_Y": float(np.max(np.abs(Y))),
    }


def _bdp_omega(gstar: float) -> float:
    """BDP Eq. 131: omega = 9 sqrt(5) M_Pl 1e-8 GeV^3 / (4 pi^(9/2) g_l sqrt(g*) v^4), g_l = 2,
    M_Pl = sqrt(8 pi) M_P(reduced), v = 246.22/sqrt(2) GeV (omega ~ 0.186 at g* = 106.75)."""
    mpl = math.sqrt(8.0 * PI) * MP_RED
    v = V_EW / math.sqrt(2.0)
    return 9.0 * math.sqrt(5.0) * mpl * 1e-8 / (4.0 * PI ** 4.5 * 2.0 * math.sqrt(gstar) * v ** 4)


def _n2_solve(p: dict, K1: float, sum_m2_GeV2: float, variant: str) -> dict:
    """N_1 network with eps_1 stripped out: dY_N/dz = -D (Y_N - Y_eq);
    dY_{B-L}/dz = -eps D (Y_N - Y_eq) - (W_ID + Delta W) Y_{B-L}  (BDP Eqs. 1-2, 12-13)."""
    gstar, M1 = p["gstar"], p["M1"]
    fs = _factor_set(variant, p["w47_factors"], N2_W47_FACTORS)
    if "Y_norm" in fs:
        y0 = 45.0 / (2.0 * PI ** 4 * gstar)       # pillar_c2.py:541 (g = 1 MB value)
    else:
        y0 = 45.0 * 2.0 / (2.0 * PI ** 4 * gstar)  # MB, g_N = 2
    if "dL2_coef" in fs:
        dW_coef = 0.186 * (106.75 / gstar) ** 0.5 * (M1 * MP_RED / V_EW ** 4) * sum_m2_GeV2   # pillar_c2.py:557
    else:
        dW_coef = _bdp_omega(gstar) * (M1 / 1e10) * (sum_m2_GeV2 * 1e18)                        # BDP Eq. 130
    if not p["dL2"]:
        dW_coef = 0.0

    def rates(z):
        kv1 = float(_bessel_k1(z))
        D = K1 * z * _k1_over_k2(z)
        W = 0.25 * K1 * z ** 3 * kv1 + dW_coef / (z * z)   # BDP Eq. 21 + Eq. 130
        return _y_eq_shape(z), D, W

    def rhs(z, u):
        e, D, W = rates(z)
        src = D * (u[0] - e)
        return [-src, -src - W * u[1]]

    def jac(z, u):
        e, D, W = rates(z)
        return [[-D, 0.0], [-D, -W]]

    sol = solve_ivp(rhs, (p["z_start"], p["z_end"]), [0.0, 0.0], method=p["method"], jac=jac,
                    rtol=p["rtol"], atol=[p["atol"]] * 2)
    if not sol.success:
        return {"ok": False, "message": str(sol.message)}
    return {"ok": True, "Y_BL_per_eps": float(sol.y[1, -1]) * y0, "Delta_W_coef": dW_coef,
            "n_rhs": int(sol.nfev)}


def _n2_params(overrides: dict) -> dict:
    p = _n2_defaults()
    for k, v in overrides.items():
        if k not in p:
            raise KeyError("unknown N2 override: %s" % k)
        p[k] = v
    return p


def _n2_point(p: dict, z13_im: float, variant: str) -> dict:
    fl = _n2_flavour(p, z13_im)
    core = _n2_solve(p, fl["K1"], fl["sum_m2_GeV2"], variant)
    out = {
        "variant": variant, "z13_im": _f(z13_im),
        "K_1": _f(fl["K1"]), "eps_1": _f(fl["eps"]), "m_tilde_1_eV": _f(fl["m_tilde_eV"]),
        "Tr_YdagY": _f(fl["trace"]), "seesaw_err": _f(fl["seesaw_err"]),
        "seesaw_err_vs_U_m_UT": _f(fl["seesaw_err_vs_U_m_UT"]), "R_orthogonality_err": _f(fl["R_orth_err"]),
        "davidson_ibarra_bound": _f(fl["di_bound"]), "max_abs_Ynu": _f(fl["max_abs_Y"]),
        "light_masses_eV": [_f(x) for x in fl["m_eV"]],
    }
    if not core.get("ok"):
        out.update({"ok": False, "eta_B": None, "message": core.get("message")})
        return out
    y_bl = fl["eps"] * core["Y_BL_per_eps"]
    eta = _s0_over_ngamma(variant) * C_SPH * y_bl
    out.update({"ok": True, "Y_BminusL_final": _f(y_bl), "eta_B": _f(eta),
                "Delta_W_coefficient": _f(core["Delta_W_coef"]), "rhs_evaluations": core["n_rhs"]})
    return out


def n2_eta(z13_im: float, variant: str = "standard", **overrides) -> dict:
    """eta_B, K_1, eps_1, Tr, seesaw error of Option N2 at one z13_im. Overrides: M1, M2, M3,
    m_lightest, z12_re, z12_im, z13_re, gstar, dL2 (bool), w47_factors (subset of
    N2_W47_FACTORS), z_start, z_end, method, rtol, atol."""
    _check_variant(variant)
    return _n2_point(_n2_params(overrides), float(z13_im), variant)


def _n2_root(p: dict, variant: str, n_grid: int = 35):
    """W47's root procedure (pillar_c2.py:610-618): scan linspace(-0.35, -0.01, 35), brentq in the
    first sign-change bracket."""
    lo, hi = _W["N2_z13_im_bracket"]
    grid = np.linspace(lo, hi, n_grid)

    def resid(z):
        r = _n2_point(p, float(z), variant)
        return (r["eta_B"] if r["eta_B"] is not None else float("nan")) - ETA_TARGET

    vals = [resid(g) for g in grid]
    for i in range(len(grid) - 1):
        a, b = vals[i], vals[i + 1]
        if math.isfinite(a) and math.isfinite(b) and a * b <= 0.0:
            return float(brentq(resid, float(grid[i]), float(grid[i + 1]), xtol=1e-10, rtol=1e-10)), vals
    return None, vals


def n2_benchmark(variant: str = "standard") -> dict:
    """Option N2 at W47's benchmark: eta_B at W47's z13_im*, K_1, eps_1, Tr, seesaw error, root, pass."""
    _check_variant(variant)
    p = _n2_params({})
    t0 = time.perf_counter()
    at_star = _n2_point(p, _W["N2_z13_im_star"], variant)
    t_solve = time.perf_counter() - t0
    root, vals = _n2_root(p, variant)
    at_root = _n2_point(p, root, variant) if root is not None else None
    ref = at_root if at_root is not None else at_star
    passes = bool(root is not None and ref["seesaw_err"] is not None and ref["seesaw_err"] < 1e-13
                  and ref["Tr_YdagY"] is not None and ref["Tr_YdagY"] < 4.0 * PI)
    return {
        "variant": variant,
        "params": {k: (v if isinstance(v, (bool, str)) or v is None else (list(v) if isinstance(v, (list, tuple)) else _f(v))) for k, v in p.items()},
        "at_w47_z13_im_star": at_star,
        "z13_im_root": _f(root),
        "at_root": at_root,
        "eta_minus_target_on_w47_grid": [_f(v) for v in vals],
        "passes_N2": passes,
        "w47_printed": {"eta_B": _W["N2_eta_B"], "K_1": _W["N2_K_1"], "eps_N1": _W["N2_eps_N1"],
                        "Tr_YdagY": _W["N2_Tr_YdagY"], "z13_im_star": _W["N2_z13_im_star"]},
        "rel_diff_eta_vs_w47": _rel(at_star.get("eta_B"), _W["N2_eta_B"]),
        "rel_diff_K1_vs_w47": _rel(at_star.get("K_1"), _W["N2_K_1"]),
        "rel_diff_eps1_vs_w47": _rel(at_star.get("eps_1"), _W["N2_eps_N1"]),
        "rel_diff_Tr_vs_w47": _rel(at_star.get("Tr_YdagY"), _W["N2_Tr_YdagY"]),
        "solve_seconds": _f(t_solve),
    }


def n2_corridor_point(M1: float, m_lightest: float, z13_re: float, z13_im: float, z12_im: float,
                      variant: str = "standard") -> dict:
    """One P2B corridor point with W47's hierarchy M2 = 4 M1, M3 = 15 M1."""
    _check_variant(variant)
    M1 = float(M1)
    p = _n2_params({"M1": M1, "M2": 4.0 * M1, "M3": 15.0 * M1, "m_lightest": float(m_lightest),
                    "z13_re": float(z13_re), "z12_im": float(z12_im)})
    r = _n2_point(p, float(z13_im), variant)
    eta = r.get("eta_B")
    r.update({
        "M1": _f(M1), "m_lightest": _f(m_lightest), "z13_re": _f(z13_re), "z12_im": _f(z12_im),
        "viable": bool(eta is not None and ETA_WINDOW[0] <= eta <= ETA_WINDOW[1]),
        "can_reach": bool(eta is not None and eta >= ETA_WINDOW[0]),
    })
    return r


# =============================================================================================
# Self-test
# =============================================================================================
def _a6(std_n1: dict, std_n2: dict) -> dict:
    """Frozen A6 rule (design_gate.json amend_triggers.A6, tolerances.boltzmann_*), judged on the
    "standard" (independent) variant at W47's own benchmark points."""
    eta1 = std_n1["at_w47_sin_delta_star"]["eta_B"]
    eta2 = std_n2["at_w47_z13_im_star"]["eta_B"]
    lo, hi = ETA_WINDOW
    checks = {
        "N1_eta_outside_window": bool(eta1 is None or not (lo <= eta1 <= hi)),
        "N2_eta_outside_window": bool(eta2 is None or not (lo <= eta2 <= hi)),
        "N1_dNeff_rel_gt_0p25": bool(std_n1["rel_diff_Delta_Neff_vs_w47"] is None or std_n1["rel_diff_Delta_Neff_vs_w47"] > 0.25),
        "N2_K1_rel_gt_0p05": bool(std_n2["rel_diff_K1_vs_w47"] is None or std_n2["rel_diff_K1_vs_w47"] > 0.05),
        "N2_eps1_rel_gt_0p05": bool(std_n2["rel_diff_eps1_vs_w47"] is None or std_n2["rel_diff_eps1_vs_w47"] > 0.05),
    }
    return {"checks": checks, "A6_fires": bool(any(checks.values())),
            "N1_eta_standard": eta1, "N2_eta_standard": eta2,
            "N1_dNeff_rel": std_n1["rel_diff_Delta_Neff_vs_w47"],
            "N2_K1_rel": std_n2["rel_diff_K1_vs_w47"], "N2_eps1_rel": std_n2["rel_diff_eps1_vs_w47"]}


def selftest() -> dict:
    """Both variants at both benchmarks, the w47 reproduction check, A6 assessment, timings."""
    t0 = time.perf_counter()
    out = {"n1": {}, "n2": {}}
    for v in VARIANTS:
        out["n1"][v] = n1_benchmark(v)
        out["n2"][v] = n2_benchmark(v)
    w1 = out["n1"]["w47"]["rel_diff_eta_vs_w47"]
    w2 = out["n2"]["w47"]["rel_diff_eta_vs_w47"]
    out["w47_variant_reproduces_printed_eta_within_1pct"] = {
        "N1": bool(w1 is not None and w1 < 0.01), "N1_rel": w1,
        "N2": bool(w2 is not None and w2 < 0.01), "N2_rel": w2,
    }
    out["A6"] = _a6(out["n1"]["standard"], out["n2"]["standard"])
    sd, zi = _W["N1_sin_delta_star"], _W["N2_z13_im_star"]
    rad1 = n1_eta(sd, "standard", method="Radau", rtol=1e-10, atol=1e-14)
    rad2 = n2_eta(zi, "standard", method="Radau", rtol=1e-10, atol=1e-14)
    out["solver_crosscheck_radau_rtol1e-10"] = {
        "N1_eta": rad1["eta_B"], "N1_rel_vs_default": _rel(out["n1"]["standard"]["at_w47_sin_delta_star"]["eta_B"], rad1["eta_B"]),
        "N1_dNeff_rel_vs_default": _rel(out["n1"]["standard"]["at_w47_sin_delta_star"]["Delta_Neff"], rad1["Delta_Neff"]),
        "N2_eta": rad2["eta_B"], "N2_rel_vs_default": _rel(out["n2"]["standard"]["at_w47_z13_im_star"]["eta_B"], rad2["eta_B"]),
    }
    attr1 = {}
    for name in N1_W47_FACTORS:
        r1 = n1_eta(sd, "standard", w47_factors=[name])
        attr1[name] = {"eta_ratio": _f(r1["eta_B"] / out["n1"]["standard"]["at_w47_sin_delta_star"]["eta_B"]),
                       "dNeff_ratio": _f(r1["Delta_Neff"] / out["n1"]["standard"]["at_w47_sin_delta_star"]["Delta_Neff"])}
    attr2 = {}
    for name in N2_W47_FACTORS:
        attr2[name] = {"eta_ratio": _f(n2_eta(zi, "standard", w47_factors=[name])["eta_B"]
                                       / out["n2"]["standard"]["at_w47_z13_im_star"]["eta_B"])}
    out["single_factor_attribution_ratio_to_standard"] = {"N1": attr1, "N2": attr2}
    out["sensitivity_at_w47_benchmark"] = {
        "N1_standard_no_annihilation": n1_eta(sd, "standard", annihilation=False)["eta_B"],
        "N1_standard_no_22_scattering": n1_eta(sd, "standard", scattering_22=False)["eta_B"],
        "N1_w47_no_annihilation": n1_eta(sd, "w47", annihilation=False)["eta_B"],
        "N1_w47_g2_gY_default_args": n1_eta(sd, "w47", g2=_W["N1_g2_M1_default_arg"], gY=_W["N1_gY_M1_default_arg"])["eta_B"],
        "N1_standard_gstar_174p75_incl_Phi1": n1_eta(sd, "standard", gstar=GSTAR + 3.0)["eta_B"],
        "N2_standard_no_dL2": n2_eta(zi, "standard", dL2=False)["eta_B"],
        "N2_w47_no_dL2": n2_eta(zi, "w47", dL2=False)["eta_B"],
    }
    # per-call timings (one network solve each)
    t = time.perf_counter()
    n1_corridor_point(0.005, 0.04, 1e12, 3.0, "standard")
    t_n1 = time.perf_counter() - t
    t = time.perf_counter()
    n2_corridor_point(2e11, 0.002, 0.5, -0.08, 0.1, "standard")
    t_n2 = time.perf_counter() - t
    out["timing_seconds"] = {"n1_corridor_point": _f(t_n1), "n2_corridor_point": _f(t_n2),
                             "selftest_total": _f(time.perf_counter() - t0)}
    out["ok"] = bool(all(out["n1"][v]["at_w47_sin_delta_star"].get("ok") for v in VARIANTS)
                     and all(out["n2"][v]["at_w47_z13_im_star"].get("ok") for v in VARIANTS))
    return out
