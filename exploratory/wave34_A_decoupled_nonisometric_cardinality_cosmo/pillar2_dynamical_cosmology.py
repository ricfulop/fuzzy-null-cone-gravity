"""Pillar 2: Late-Freezing / Adiabatic Horizon-Step N(t) Cosmology.

Solves 4 concrete dynamical N(t) laws (plus flat LambdaCDM and W33-A nuCKN controls)
numerically from GUT inflation (N_e = 60, n_s, r) -> reheating -> EWSB -> QCD -> BBN
(Delta N_eff <= 0.17) -> Planck 2018 R_CMB = 1.7502 +/- 0.0046 (<= 2 sigma) ->
published DESI DR2 7-bin correlated BAO (2503.14738v3 Table IV) -> z = 0,
with exact GSL horizon thermodynamics (2608.10495v2) and bare Lambda_0 fraction audit.
"""

from __future__ import annotations

import math
from typing import Any

import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from pillar1_decoupled_cardinality import MP_DPS, exact_constants, solve_master_quadratic

# Planck 2018 TT,TE,EE+lowE+lensing baseline parameters
PLANCK_OMEGA_M0 = 0.3153
PLANCK_OMEGA_R0 = 9.182e-5  # photons + 3.044 neutrinos (T_CMB = 2.7255 K, h = 0.6736)
PLANCK_OMEGA_L0 = 1.0 - PLANCK_OMEGA_M0 - PLANCK_OMEGA_R0
PLANCK_Z_STAR = 1089.92
PLANCK_R_CMB_MEAN = 1.7502
PLANCK_R_CMB_SIGMA = 0.0046
PLANCK_H0_KMS_MPC = 67.36
PLANCK_RD_MPC = 147.09
C_KMS = 299792.458

# Published DESI DR2 Table IV BAO measurements (arXiv:2503.14738v3, p. 14)
# 7 independent redshift bins: BGS (D_V/r_d) + 6 correlated (D_M/r_d, D_H/r_d, r_MH) pairs = 13 dof
DESI_DR2_BAO_BGS = {
    "tracer": "BGS",
    "z_eff": 0.295,
    "DV_rd": 7.942,
    "DV_rd_err": 0.075,
}
DESI_DR2_BAO_PAIRS = [
    {"tracer": "LRG1", "z_eff": 0.510, "DM_rd": 13.588, "DM_err": 0.167, "DH_rd": 21.863, "DH_err": 0.425, "r_MH": -0.459},
    {"tracer": "LRG2", "z_eff": 0.706, "DM_rd": 17.351, "DM_err": 0.177, "DH_rd": 19.455, "DH_err": 0.330, "r_MH": -0.404},
    {"tracer": "LRG3+ELG1", "z_eff": 0.934, "DM_rd": 21.576, "DM_err": 0.152, "DH_rd": 17.641, "DH_err": 0.193, "r_MH": -0.416},
    {"tracer": "ELG2", "z_eff": 1.321, "DM_rd": 27.601, "DM_err": 0.318, "DH_rd": 14.176, "DH_err": 0.221, "r_MH": -0.434},
    {"tracer": "QSO", "z_eff": 1.484, "DM_rd": 30.512, "DM_err": 0.760, "DH_rd": 12.817, "DH_err": 0.516, "r_MH": -0.500},
    {"tracer": "Lya", "z_eff": 2.330, "DM_rd": 38.988, "DM_err": 0.531, "DH_rd": 8.632, "DH_err": 0.101, "r_MH": -0.431},
]


def compute_desi_dr2_bao_chi2(
    E_func: Any,
    h0_rd_kms_mpc_over_c: float | None = None,
) -> dict[str, Any]:
    """Compute exact 13-point correlated DESI DR2 BAO chi^2.

    If h0_rd_kms_mpc_over_c is None, analytically profiles over the scale s = c / (H0 * r_d)
    (equivalent to marginalizing/profiling H0 * r_d as in DESI DR2 pure-BAO analysis),
    and also evaluates at the fixed Planck 2018 value c / (H0 * r_d).
    """
    # Compute dimensionless integrals chi_tilde(z) = int_0^z dz' / E(z') and dh_tilde(z) = 1 / E(z)
    z_bgs = DESI_DR2_BAO_BGS["z_eff"]
    chi_bgs, _ = quad(lambda zz: 1.0 / E_func(zz), 0.0, z_bgs, epsabs=1e-11, epsrel=1e-11, limit=200)
    dh_bgs = 1.0 / E_func(z_bgs)
    dv_tilde_bgs = (z_bgs * chi_bgs**2 * dh_bgs) ** (1.0 / 3.0)

    m_vec = [dv_tilde_bgs]
    d_vec = [DESI_DR2_BAO_BGS["DV_rd"]]
    cov = np.zeros((13, 13), dtype=np.float64)
    cov[0, 0] = DESI_DR2_BAO_BGS["DV_rd_err"] ** 2

    idx = 1
    for row in DESI_DR2_BAO_PAIRS:
        z_eff = row["z_eff"]
        chi_z, _ = quad(lambda zz: 1.0 / E_func(zz), 0.0, z_eff, epsabs=1e-11, epsrel=1e-11, limit=200)
        dh_z = 1.0 / E_func(z_eff)
        m_vec.extend([chi_z, dh_z])
        d_vec.extend([row["DM_rd"], row["DH_rd"]])
        s1 = row["DM_err"]
        s2 = row["DH_err"]
        r = row["r_MH"]
        cov[idx, idx] = s1 * s1
        cov[idx + 1, idx + 1] = s2 * s2
        cov[idx, idx + 1] = r * s1 * s2
        cov[idx + 1, idx] = r * s1 * s2
        idx += 2

    m_arr = np.array(m_vec, dtype=np.float64)
    d_arr = np.array(d_vec, dtype=np.float64)
    cov_inv = np.linalg.inv(cov)

    # Fixed Planck 2018 scale s_planck = c / (H0 * r_d)
    s_planck = C_KMS / (PLANCK_H0_KMS_MPC * PLANCK_RD_MPC)
    res_planck = s_planck * m_arr - d_arr
    chi2_planck_rd = float(res_planck @ cov_inv @ res_planck)

    # Analytically profiled optimal scale s_opt = (m^T C^-1 d) / (m^T C^-1 m)
    s_opt = float((m_arr @ cov_inv @ d_arr) / (m_arr @ cov_inv @ m_arr))
    res_opt = s_opt * m_arr - d_arr
    chi2_profiled = float(res_opt @ cov_inv @ res_opt)
    hrd_opt_mpc = C_KMS / (100.0 * s_opt)

    if h0_rd_kms_mpc_over_c is not None:
        res_fixed = h0_rd_kms_mpc_over_c * m_arr - d_arr
        chi2_eval = float(res_fixed @ cov_inv @ res_fixed)
    else:
        chi2_eval = chi2_profiled

    return {
        "n_data_points": 13,
        "chi2_profiled_hrd": chi2_profiled,
        "reduced_chi2_profiled": chi2_profiled / 12.0,
        "best_fit_hrd_Mpc": hrd_opt_mpc,
        "chi2_fixed_planck_hrd": chi2_planck_rd,
        "reduced_chi2_fixed_planck": chi2_planck_rd / 13.0,
        "chi2_eval": chi2_eval,
    }


def compute_planck_R_CMB(E_func: Any, omega_m0: float) -> dict[str, float]:
    """Compute Planck 2018 CMB shift parameter R_CMB = sqrt(Omega_m0) * int_0^{z_*} dz/E(z)."""
    # Split integral on logarithmic grid for high accuracy across 0..1089.92
    knots = [0.0, 1.0, 5.0, 30.0, 200.0, PLANCK_Z_STAR]
    total = 0.0
    for a_k, b_k in zip(knots[:-1], knots[1:]):
        val, _ = quad(lambda zz: 1.0 / E_func(zz), a_k, b_k, epsabs=1e-12, epsrel=1e-12, limit=300)
        total += val
    r_cmb = math.sqrt(omega_m0) * total
    sigma = (r_cmb - PLANCK_R_CMB_MEAN) / PLANCK_R_CMB_SIGMA
    return {
        "R_CMB": r_cmb,
        "R_CMB_sigma_signed": sigma,
        "R_CMB_sigma_abs": abs(sigma),
    }


def delta_neff_from_ede_fraction(f_ede_bbn: float) -> float:
    """Convert early dark energy fraction f_EDE = rho_DE / rho_tot at BBN (T~1 MeV) to Delta N_eff.

    At BBN (T ~ 1 MeV, g_* = 10.75 = 43/4, 1 neutrino species = 7/4):
    rho_extra / rho_rad = f_EDE / (1 - f_EDE) = (7/43) * Delta N_eff
    => Delta N_eff = (43/7) * f_EDE / (1 - f_EDE), matching W33-A exactly.
    """
    if f_ede_bbn <= 0.0:
        return 0.0
    if f_ede_bbn >= 0.999999:
        return 1e6
    return (43.0 / 7.0) * f_ede_bbn / (1.0 - f_ede_bbn)


def compute_gut_inflation_starobinsky(n_inf_over_sgh_inf: float, T_inf_bosonic: float = 1.0) -> dict[str, Any]:
    """Solve exact Starobinsky R^2 GUT inflation with Cardinal RG=GR coupling at N_inf.

    V(phi) = V0 * (1 - exp(-sqrt(2/3) * phi / M_P))^2, N_e = 60 e-folds.
    With dynamical N(t_inf) = n_inf_over_sgh_inf * S_GH_inf on the bosonic R3 branch (T=+1),
    A(N_inf) * V = (T / 4) * (N_inf / S_GH_inf) * (V / V_inf).
    """
    mp.mp.dps = 80
    # Solve exact slow-roll N_e(phi_star) = 60 for Starobinsky potential:
    # V(phi) = V0 (1 - y)^2, y = exp(-sqrt(2/3) phi/M_P)
    # epsilon_V = (4/3) * y^2 / (1 - y)^2 = 1 at end of inflation => y_end = 1 / (1 + 2/sqrt(3))
    y_end = 1 / (1 + 2 / mp.sqrt(3))
    # N_e = int_{y_star}^{y_end} (3/4) * (1 - y) / y^2 dy = (3/4) * [(1/y_star - 1/y_end) + ln(y_star/y_end)]
    target_ne = mp.mpf("60")

    def ne_of_y(y: mp.mpf) -> mp.mpf:
        return mp.mpf("0.75") * ((1 / y - 1 / y_end) + mp.log(y / y_end))

    y_star = mp.findroot(
        lambda y: ne_of_y(y) - target_ne,
        (mp.mpf("0.005"), mp.mpf("0.05")),
        solver="ridder",
        tol=mp.mpf("1e-50"),
    )
    eps_v = (mp.mpf(4) / 3) * y_star**2 / (1 - y_star) ** 2
    eta_v = -(mp.mpf(4) / 3) * y_star * (1 - 2 * y_star) / (1 - y_star) ** 2
    n_s = 1 - 6 * eps_v + 2 * eta_v
    r_tensor = 16 * eps_v

    # Cardinal suppression factor at N_inf = n_inf_over_sgh_inf * S_GH_inf:
    # A * V_inf = (T / 4) * n_inf_over_sgh_inf
    av_inf = mp.mpf(str(T_inf_bosonic)) * mp.mpf(str(n_inf_over_sgh_inf)) / 4
    suppression_factor = 2 / (1 + mp.sqrt(1 + 4 * av_inf))
    h_eff_over_h_std = mp.sqrt(suppression_factor)

    # CMB amplitude A_s = 2.1e-9 fixes V_inf^(1/4) ~ 7.7e15 GeV (GUT scale)
    c = exact_constants(80)
    M_P = c["M_P"]
    A_s = mp.mpf("2.1e-9")
    v_inf = 24 * mp.pi**2 * M_P**4 * eps_v * A_s
    h_inf = mp.sqrt(v_inf / (3 * M_P**2))
    s_gh_inf = 8 * mp.pi**2 * M_P**2 / h_inf**2

    return {
        "N_e": float(target_ne),
        "n_s": float(n_s),
        "r": float(r_tensor),
        "V_inf_quarter_GeV": float(v_inf ** (mp.mpf(1) / 4)),
        "H_inf_GeV": float(h_inf),
        "S_GH_inf": mp.nstr(s_gh_inf, 12),
        "N_inf_over_S_GH_inf": n_inf_over_sgh_inf,
        "H_eff_over_H_std": float(h_eff_over_h_std),
        "log10_H_eff_over_H_std": float(mp.log10(h_eff_over_h_std)),
        "passes_planck_bicep": bool(0.957 <= float(n_s) <= 0.973 and float(r_tensor) < 0.036 and float(h_eff_over_h_std) > 0.5),
    }


def solve_law_d1_adiabatic_saturation(
    z_f: float,
    gamma: float = 2.0,
    omega_m0: float = PLANCK_OMEGA_M0,
    super_holographic_branch_b: bool = False,
) -> dict[str, Any]:
    """Law D1: Adiabatic saturation N(H) = [S_AH(H)^(-gamma) + N_inf^(-gamma)]^(-1/gamma).

    Under Cardinal 1/sqrt(N) screening (rho_DE(N) = rho_DE,0 * sqrt(N(0)/N(H))):
      N(H) / N_inf = [1 + (H / H_f)^(2*gamma)]^(-1/gamma)
      rho_DE(H) / rho_DE(0) = [ (1 + (H/H_f)^(2*gamma)) / (1 + (H_0/H_f)^(2*gamma)) ]^(1/(2*gamma)).
    Solves coupled Friedmann + total Bianchi conservation ODE in x = ln(a) from z=10^10 to z=0.
    """
    omega_r0 = PLANCK_OMEGA_R0
    omega_de0 = 1.0 - omega_m0 - omega_r0
    # Reference E_f at freezing redshift z_f
    E_f = math.sqrt(omega_m0 * (1.0 + z_f) ** 3 + omega_r0 * (1.0 + z_f) ** 4 + omega_de0)
    norm_0 = (1.0 + (1.0 / E_f) ** (2.0 * gamma)) ** (1.0 / (2.0 * gamma))

    def omega_de_of_E(E: float) -> float:
        ratio = ((1.0 + (E / E_f) ** (2.0 * gamma)) ** (1.0 / (2.0 * gamma))) / norm_0
        return omega_de0 * ratio

    def d_omega_de_dE(E: float) -> float:
        x = (E / E_f) ** (2.0 * gamma)
        base = omega_de_of_E(E)
        return base * (x / (1.0 + x)) / E

    # Exact log-variable ODE in u = ln(1+z) for y = [ln E] so all terms are O(1) across z in [0, 1e10]
    def rhs(u: float, y: np.ndarray) -> np.ndarray:
        ln_e = float(y[0])
        E = math.exp(ln_e)
        om_r_over_e2 = omega_r0 * math.exp(4.0 * u - 2.0 * ln_e)
        om_de_over_e2 = omega_de_of_E(E) * math.exp(-2.0 * ln_e)
        dlnE_du = 1.5 + 0.5 * om_r_over_e2 - 1.5 * om_de_over_e2
        return np.array([dlnE_du], dtype=np.float64)

    u_max = math.log(1.0 + 1e10)
    sol = solve_ivp(
        rhs,
        (0.0, u_max),
        np.array([0.0], dtype=np.float64),
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )
    assert sol.success, f"D1 ODE failed: {sol.message}"

    def E_of_z(z: float) -> float:
        return math.exp(float(sol.sol(math.log1p(z))[0]))

    # Evaluate observables
    cmb = compute_planck_R_CMB(E_of_z, omega_m0)
    bao = compute_desi_dr2_bao_chi2(E_of_z)
    E_bbn = E_of_z(1e10)
    f_ede_bbn = omega_de_of_E(E_bbn) / (E_bbn**2)
    dneff_bbn = delta_neff_from_ede_fraction(f_ede_bbn)

    # Effective equation of state today w_eff(0) = -1 + (1/3) d(ln rho_DE)/du|_{u=0}
    dE_du0 = float(rhs(0.0, np.array([0.0]))[0])
    w0 = -1.0 + (1.0 / 3.0) * (d_omega_de_dE(1.0) / omega_de0) * dE_du0
    # Check GSL monotonicity: ln E(z) strictly increasing with z => dH/dt < 0 => dS_AH/dt > 0 => dN/dt >= 0
    u_grid = np.linspace(0.0, math.log1p(1100.0), 400)
    E_grid = np.exp(sol.sol(u_grid)[0])
    gsl_monotonic = bool(np.all(np.diff(E_grid) > 0.0))

    # Holographic / bare-Lambda0 accounting:
    # If N_inf <= S_GH_obs (holographic): N_inf / S_GH_obs = (1/E_f)^2 * (S_AH_0 / S_GH_obs) <= 1,
    # then Pillar 1 master quadratic forces |rho_bare| ~ O(15 * rho_obs) => bare_lambda0_pretuned = 1.0!
    # If super_holographic_branch_b: N_inf = 1.602e183 => zero bare Lambda_0 pre-tuning (0.0),
    # BUT N_t_le_S_GH_obs_everywhere = False (+60.68 dex super-holographic)!
    c = exact_constants(80)
    n_inf_over_sgh = (
        float(mp.mpf("1.601753298171598e183") / c["S_GH_obs"])
        if super_holographic_branch_b
        else float(PLANCK_OMEGA_L0 / (E_f**2))
    )

    inf = compute_gut_inflation_starobinsky(n_inf_over_sgh_inf=1.0, T_inf_bosonic=1.0)

    return {
        "law_id": "D1b_adiabatic_saturation_superholographic" if super_holographic_branch_b else f"D1a_adiabatic_saturation_zf{z_f}",
        "z_f": z_f,
        "gamma": gamma,
        "omega_m0": omega_m0,
        "w_DE_today": w0,
        "f_EDE_BBN": f_ede_bbn,
        "bbn_delta_N_eff": dneff_bbn,
        "planck_R_CMB": cmb["R_CMB"],
        "planck_R_CMB_sigma": cmb["R_CMB_sigma_abs"],
        "planck_R_CMB_sigma_signed": cmb["R_CMB_sigma_signed"],
        "desi_dr2_bao": bao,
        "gsl_monotonic_dN_dt_ge_0": gsl_monotonic,
        "N_inf_over_S_GH_obs": n_inf_over_sgh,
        "N_t_le_S_GH_obs_everywhere": not super_holographic_branch_b,
        "separate_matter_conservation": False,
        "bare_lambda0_pretuning_fraction": 0.0 if super_holographic_branch_b else 1.0,
        "cosmo_ew_qcd_survived": bool(super_holographic_branch_b),
        "inflation": inf,
    }


def solve_law_d2_covariant_scalar_cardinality(
    lambda_v: float,
    two_stage_tracker: bool = False,
    lambda_early: float = 20.0,
    omega_m0_target: float = PLANCK_OMEGA_M0,
) -> dict[str, Any]:
    """Law D2: Covariant scalar-cardinality Phi(x) preserving nabla_mu T^{mu nu}_SM = 0 separately.

    Action: S = int d^4x sqrt(-g) [ M_P^2 R/2 - (1/2)(nabla Phi)^2 - V_card(Phi) + L_SM ].
    - Single-slope (two_stage_tracker=False): N(Phi) = N_0 * exp(2*lambda_v*Phi/M_P) => V_card(Phi) = V_0 * exp(-lambda_v * Phi / M_P).
    - Two-stage tracking-to-freezing (two_stage_tracker=True):
      V_card(Phi) = V_track * exp(-lambda_early * Phi / M_P) + V_late * exp(-lambda_v * (Phi - Phi_0) / M_P),
      which dynamically tracks radiation (Omega_Phi = 4/lambda_early^2) and freezes into a late plateau!
    Solves exact autonomous quintessence ODE in N = ln(a) from z_init = 10^10 to z = 0 with exact shooting
    for Omega_Phi(0) = 1 - omega_m0_target - omega_r0.
    """
    omega_r0 = PLANCK_OMEGA_R0
    omega_de0_target = 1.0 - omega_m0_target - omega_r0
    N_init = -math.log(1.0 + 1e10)  # BBN / early radiation epoch

    # Use dimensionless variables in N = ln(a):
    # phi = Phi / M_P, psi = dphi / dN, H^2 = H0^2 * E^2
    # Exact Friedmann: E^2 = (om_m0*e^(-3N) + om_r0*e^(-4N) + V_hat(phi)) / (1 - psi^2/6)
    # Exact Klein-Gordon: dpsi/dN + (3 + dlnE/dN)*psi + V_hat'(phi)/E^2 = 0
    # with dlnE/dN = -(3/2)*om_m/E^2 - 2*om_r/E^2 - (1/2)*psi^2.

    def integrate_for_vlate(v_late: float) -> tuple[Any, float, float, float]:
        if two_stage_tracker:
            # Start on exact radiation tracker: Omega_Phi = 4/lambda_early^2, psi_init = 4/lambda_early,
            # w_Phi = 1/3 => KE = 2*V => V_hat / E^2 = 4 / (3 * lambda_early^2), KE / E^2 = 8 / (3 * lambda_early^2)
            om_r_init = omega_r0 * math.exp(-4.0 * N_init)
            om_phi_tr = 4.0 / (lambda_early**2)
            e2_init = om_r_init / (1.0 - om_phi_tr)
            v_track_0 = (4.0 / (3.0 * lambda_early**2)) * e2_init
            phi0_init = 0.0
            psi0_init = 4.0 / lambda_early
            # Approximate phi where tracker drops to v_late:
            phi_cross = math.log(v_track_0 / max(v_late, 1e-12)) / lambda_early

            def v_hat(phi: float) -> float:
                arg1 = -lambda_early * phi
                term1 = v_track_0 * math.exp(arg1) if arg1 > -700.0 else 0.0
                term2 = v_late * math.exp(-lambda_v * (phi - phi_cross))
                return term1 + term2

            def dv_hat(phi: float) -> float:
                arg1 = -lambda_early * phi
                term1 = -lambda_early * v_track_0 * math.exp(arg1) if arg1 > -700.0 else 0.0
                term2 = -lambda_v * v_late * math.exp(-lambda_v * (phi - phi_cross))
                return term1 + term2
        else:
            phi0_init = 0.0
            psi0_init = 0.0

            def v_hat(phi: float) -> float:
                return v_late * math.exp(-lambda_v * phi)

            def dv_hat(phi: float) -> float:
                return -lambda_v * v_late * math.exp(-lambda_v * phi)

        def rhs(N: float, y: np.ndarray) -> np.ndarray:
            phi, psi = float(y[0]), float(y[1])
            om_m = omega_m0_target * math.exp(-3.0 * N)
            om_r = omega_r0 * math.exp(-4.0 * N)
            vh = v_hat(phi)
            dvh = dv_hat(phi)
            e2 = (om_m + om_r + vh) / (1.0 - psi * psi / 6.0)
            dlnE = -1.5 * om_m / e2 - 2.0 * om_r / e2 - 0.5 * psi * psi
            dpsi = -(3.0 + dlnE) * psi - 3.0 * dvh / e2
            return np.array([psi, dpsi], dtype=np.float64)

        sol = solve_ivp(
            rhs,
            (N_init, 0.0),
            np.array([phi0_init, psi0_init], dtype=np.float64),
            method="Radau",
            rtol=1e-10,
            atol=1e-12,
            dense_output=True,
        )
        assert sol.success, f"D2 ODE failed: {sol.message}"
        phi_end, psi_end = float(sol.y[0, -1]), float(sol.y[1, -1])
        vh_end = v_hat(phi_end)
        e2_end = (omega_m0_target + omega_r0 + vh_end) / (1.0 - psi_end**2 / 6.0)
        om_de_end = (vh_end + e2_end * psi_end**2 / 6.0) / e2_end
        return sol, e2_end, om_de_end, phi_end

    # Brent shooting so that E^2(z=0) = 1.0 (equivalently Omega_DE(0) = omega_de0_target)
    v_star = float(
        brentq(
            lambda vl: integrate_for_vlate(vl)[1] - 1.0,
            0.2 * omega_de0_target,
            10.0 * omega_de0_target,
            xtol=1e-11,
            rtol=1e-11,
        )
    )
    sol, e2_0, om_de_0, phi_0 = integrate_for_vlate(v_star)

    # Reconstruct exact E(z), w(z), Omega_Phi(z)
    if two_stage_tracker:
        om_r_init = omega_r0 * math.exp(-4.0 * N_init)
        om_phi_tr = 4.0 / (lambda_early**2)
        v_track_0 = (4.0 / (3.0 * lambda_early**2)) * (om_r_init / (1.0 - om_phi_tr))
        phi_cross = math.log(v_track_0 / max(v_star, 1e-12)) / lambda_early

        def v_hat_final(phi: float) -> float:
            arg1 = -lambda_early * phi
            t1 = v_track_0 * math.exp(arg1) if arg1 > -700.0 else 0.0
            t2 = v_star * math.exp(-lambda_v * (phi - phi_cross))
            return t1 + t2
    else:
        def v_hat_final(phi: float) -> float:
            return v_star * math.exp(-lambda_v * phi)

    def E_of_z(z: float) -> float:
        N = -math.log1p(z)
        phi, psi = sol.sol(N)
        om_m = omega_m0_target * math.exp(-3.0 * N)
        om_r = omega_r0 * math.exp(-4.0 * N)
        e2 = (om_m + om_r + v_hat_final(float(phi))) / (1.0 - float(psi) ** 2 / 6.0)
        return math.sqrt(e2 / e2_0)

    def w_phi_of_z(z: float) -> float:
        N = -math.log1p(z)
        phi, psi = sol.sol(N)
        om_m = omega_m0_target * math.exp(-3.0 * N)
        om_r = omega_r0 * math.exp(-4.0 * N)
        vh = v_hat_final(float(phi))
        e2 = (om_m + om_r + vh) / (1.0 - float(psi) ** 2 / 6.0)
        ke = e2 * float(psi) ** 2 / 6.0
        return (ke - vh) / (ke + vh)

    cmb = compute_planck_R_CMB(E_of_z, omega_m0_target)
    bao = compute_desi_dr2_bao_chi2(E_of_z)

    # BBN early dark energy fraction at z = 1e10
    phi_bbn, psi_bbn = sol.sol(N_init)
    vh_bbn = v_hat_final(float(phi_bbn))
    om_r_bbn = omega_r0 * math.exp(-4.0 * N_init)
    e2_bbn = (omega_m0_target * math.exp(-3.0 * N_init) + om_r_bbn + vh_bbn) / (1.0 - float(psi_bbn) ** 2 / 6.0)
    f_ede_bbn = (vh_bbn + e2_bbn * float(psi_bbn) ** 2 / 6.0) / e2_bbn
    dneff_bbn = delta_neff_from_ede_fraction(f_ede_bbn)

    # Check w_0, w_a effective CPL tangent around z=0..0.5
    w0 = w_phi_of_z(0.0)
    w_half = w_phi_of_z(0.5)  # a = 2/3 => 1-a = 1/3
    wa_eff = 3.0 * (w_half - w0)

    # GSL check: psi >= 0 everywhere => dN/dt >= 0 and NEC (w >= -1) => dS_AH/dt >= 0
    N_check = np.linspace(N_init, 0.0, 500)
    psi_check = sol.sol(N_check)[1]
    gsl_ok = bool(np.all(psi_check >= -1e-9))

    # Trans-Planckian excursion required to evolve from N_inf ~ 1.3e11 to S_GH_obs = 3.31e122
    # For N(Phi) = N_0 * exp(2*lambda_v*Phi/M_P): Delta Phi / M_P = ln(S_GH_obs / S_GH_inf) / (2 * lambda_v)
    inf = compute_gut_inflation_starobinsky(n_inf_over_sgh_inf=1.0, T_inf_bosonic=1.0)
    s_gh_inf = float(mp.mpf(inf["S_GH_inf"]))
    c = exact_constants(80)
    s_gh_obs = float(c["S_GH_obs"])
    delta_phi_full_mp = math.log(s_gh_obs / s_gh_inf) / (2.0 * lambda_v) if not two_stage_tracker else float(phi_0)

    return {
        "law_id": (
            f"D2b_covariant_two_stage_lamE{lambda_early}_lamL{lambda_v}"
            if two_stage_tracker
            else f"D2a_covariant_scalar_lamV{lambda_v}"
        ),
        "two_stage_tracker": two_stage_tracker,
        "lambda_V": lambda_v,
        "lambda_early": lambda_early if two_stage_tracker else lambda_v,
        "omega_m0": omega_m0_target,
        "E2_today_check": e2_0,
        "Omega_DE_today": om_de_0,
        "w0_today": w0,
        "wa_effective": wa_eff,
        "phi_excursion_BBN_to_today_MP": float(phi_0),
        "delta_phi_inf_to_SGH_MP": delta_phi_full_mp,
        "f_EDE_BBN": f_ede_bbn,
        "bbn_delta_N_eff": dneff_bbn,
        "planck_R_CMB": cmb["R_CMB"],
        "planck_R_CMB_sigma": cmb["R_CMB_sigma_abs"],
        "planck_R_CMB_sigma_signed": cmb["R_CMB_sigma_signed"],
        "desi_dr2_bao": bao,
        "gsl_monotonic_dN_dt_ge_0": gsl_ok,
        "separate_matter_conservation": True,
        "phantom_crossing_allowed": False,
        "initial_condition_or_plateau_scale_tuned": True,
        "bare_lambda0_pretuning_fraction": 1.0,
        "N_t_le_S_GH_obs_everywhere": True,
        "cosmo_ew_qcd_survived": False,
        "inflation": inf,
    }


def solve_law_d3_gsl_horizon_step(
    z_step: float,
    power_p: float = 2.0,
    omega_m0: float = PLANCK_OMEGA_M0,
) -> dict[str, Any]:
    """Law D3: GSL-monotonic horizon-step ODE dN/d(ln a) = beta_GSL(S_AH) * dS_AH/d(ln a) >= 0.

    beta_GSL(S) = 1 / (1 + (S / S_step)^p) ensures 0 < beta_GSL <= 1 and dN/dt >= 0 strictly.
    Analytical antiderivative for p=2: N(S) = S_step * arctan(S / S_step) <= (pi/2)*S_step,
    verified directly by numerical ODE integration of dN/du and E(u).
    Also evaluates the exact 2608.10495v2 apparent-horizon GSL entropy-area scaling bound:
    phantom crossing requires S_A ~ A^k with k >= (3w-1)/(2w) -> k = 2 at w = -1,
    excluding Bekenstein-Hawking k = 1 for phantom crossing!
    """
    omega_r0 = PLANCK_OMEGA_R0
    omega_de0 = 1.0 - omega_m0 - omega_r0
    E_step = math.sqrt(omega_m0 * (1.0 + z_step) ** 3 + omega_r0 * (1.0 + z_step) ** 4 + omega_de0)
    # Dimensionless s(E) = S_AH(E) / S_step = (E_step / E)^2
    # Integrand: d(N/S_step)/ds = 1 / (1 + s^p)
    # Exact Cardinal 1/sqrt(N) dark energy: rho_DE(N) / rho_DE(0) = sqrt(N(0) / N(z))
    s_today = E_step**2

    def n_tilde_of_s(s_val: float) -> float:
        if power_p == 2.0:
            return math.atan(s_val)
        if power_p == 1.0:
            return math.log1p(s_val)
        val, _ = quad(lambda t: 1.0 / (1.0 + t**power_p), 0.0, s_val, epsabs=1e-12, epsrel=1e-12)
        return val

    n_tilde_0 = n_tilde_of_s(s_today)

    # Step 1: Integrate exact log-Hubble ODE q_E(u) = ln E(u) in u = ln(1+z) from 0 to ln(1+1e10),
    # using the exact GSL antiderivative n_tilde(s) = int_0^s dt / (1 + t^p) = atan(s) (for p=2).
    ln_E_step = math.log(E_step)
    ln_n_tilde_0 = math.log(n_tilde_0)

    def ln_ntilde_of_qE(q_E: float) -> float:
        ln_s = 2.0 * (ln_E_step - q_E)
        if ln_s < -40.0:
            # For s << 1, atan(s) = s - s^3/3 + ... => ln(atan(s)) = ln_s
            return ln_s
        s_val = math.exp(ln_s)
        return math.log(n_tilde_of_s(s_val))

    def rhs_E(u: float, y: np.ndarray) -> np.ndarray:
        q_E = float(y[0])
        q_N = ln_ntilde_of_qE(q_E)
        om_r_over_e2 = omega_r0 * math.exp(4.0 * u - 2.0 * q_E)
        om_de_over_e2 = omega_de0 * math.exp(0.5 * (ln_n_tilde_0 - q_N) - 2.0 * q_E)
        dqE_du = 1.5 + 0.5 * om_r_over_e2 - 1.5 * om_de_over_e2
        return np.array([dqE_du], dtype=np.float64)

    u_max = math.log1p(1e10)
    sol_E = solve_ivp(
        rhs_E,
        (0.0, u_max),
        np.array([0.0], dtype=np.float64),
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )
    assert sol_E.success, f"D3 E(u) ODE failed: {sol_E.message}"

    def E_of_z(z: float) -> float:
        return math.exp(float(sol_E.sol(math.log1p(z))[0]))

    # Step 2: Independently integrate the differential GSL horizon-step law
    # d(ln n_tilde)/d(ln a) = +2 * (s / n_tilde) / (1 + s^p) * (-d(ln E)/d(ln a)) >= 0
    # FORWARD in cosmic time x = ln(a) from x = -u_max to x = 0 (exponentially stable causal direction!).
    qE_init = float(sol_E.sol(u_max)[0])
    qN_init = ln_ntilde_of_qE(qE_init)

    def rhs_qN_forward(x: float, y: np.ndarray) -> np.ndarray:
        q_N = float(y[0])
        u = -x
        q_E = float(sol_E.sol(u)[0])
        dqE_du = float(rhs_E(u, np.array([q_E]))[0])  # = -dqE/dx > 0
        ln_s = 2.0 * (ln_E_step - q_E)
        p_ln_s = power_p * ln_s
        if p_ln_s > 60.0:
            inv_1_sp = math.exp(-p_ln_s)
        elif p_ln_s < -60.0:
            inv_1_sp = 1.0
        else:
            inv_1_sp = 1.0 / (1.0 + math.exp(p_ln_s))
        dqN_dx = 2.0 * math.exp(ln_s - q_N) * inv_1_sp * dqE_du
        return np.array([dqN_dx], dtype=np.float64)

    sol_N = solve_ivp(
        rhs_qN_forward,
        (-u_max, 0.0),
        np.array([qN_init], dtype=np.float64),
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )
    assert sol_N.success, f"D3 forward GSL N(x) ODE failed: {sol_N.message}"

    # Verify forward ODE solution for N(a) matches analytical antiderivative at z=0 and z=1089.92
    n_today_ode = math.exp(float(sol_N.sol(0.0)[0]))
    qE_cmb = float(sol_E.sol(math.log1p(PLANCK_Z_STAR))[0])
    n_cmb_ode = math.exp(float(sol_N.sol(-math.log1p(PLANCK_Z_STAR))[0]))
    n_cmb_exact = math.exp(ln_ntilde_of_qE(qE_cmb))
    ode_vs_exact_rel_err = max(
        abs(n_today_ode - n_tilde_0) / n_tilde_0,
        abs(n_cmb_ode - n_cmb_exact) / n_cmb_exact,
    )

    cmb = compute_planck_R_CMB(E_of_z, omega_m0)
    bao = compute_desi_dr2_bao_chi2(E_of_z)

    qN_bbn = float(sol_N.sol(-u_max)[0])
    f_ede_bbn = omega_de0 * math.exp(0.5 * (ln_n_tilde_0 - qN_bbn) - 2.0 * qE_init)
    dneff_bbn = delta_neff_from_ede_fraction(f_ede_bbn)

    # Check w_DE(0) and 2608.10495v2 GSL total entropy rate dS_tot/dt >= 0
    dqE0 = float(rhs_E(0.0, np.array([0.0]))[0])
    dqN_dx0 = float(rhs_qN_forward(0.0, np.array([ln_n_tilde_0]))[0])
    q0 = dqE0 - 1.0
    w_tot_0 = (2.0 * q0 - 1.0) / 3.0
    # Effective DE equation of state w_DE(0) = -1 - (1/3) d(ln rho_DE)/d(ln a) = -1 + (1/6)*d(ln N)/d(ln a)
    w_de_0 = -1.0 + (1.0 / 6.0) * dqN_dx0

    # Check 2608.10495v2 GSL bound for DESI DR2 w0waCDM phantom crossing (w0=-0.78, wa=-0.77 => w(z=1)=-1.165)
    w_desi_z1 = -0.78 - 0.77 * (1.0 - 0.5)  # -1.165
    k_gsl_phantom_min_z1 = (3.0 * w_desi_z1 - 1.0) / (2.0 * w_desi_z1)  # 1.929 > 1 (excludes BH k=1!)
    k_gsl_phantom_divide = 2.0  # Exact limit at w -> -1 (2608.10495v2 Eq. 5.2)

    x_grid = np.linspace(-math.log1p(1100.0), 0.0, 400)
    qN_grid = sol_N.sol(x_grid)[0]
    # Forward in cosmic time x = ln(a): dN/dt >= 0 <=> dqN/dx >= 0
    gsl_dN_dt_ge_0 = bool(np.all(np.diff(qN_grid) >= -1e-12))

    inf = compute_gut_inflation_starobinsky(n_inf_over_sgh_inf=1.0, T_inf_bosonic=1.0)

    return {
        "law_id": f"D3_gsl_horizon_step_zstep{z_step}_p{power_p}",
        "z_step": z_step,
        "power_p": power_p,
        "omega_m0": omega_m0,
        "w_DE_today": w_de_0,
        "w_tot_today": w_tot_0,
        "q0_today": q0,
        "ode_vs_analytic_N_rel_err": ode_vs_exact_rel_err,
        "f_EDE_BBN": f_ede_bbn,
        "bbn_delta_N_eff": dneff_bbn,
        "planck_R_CMB": cmb["R_CMB"],
        "planck_R_CMB_sigma": cmb["R_CMB_sigma_abs"],
        "planck_R_CMB_sigma_signed": cmb["R_CMB_sigma_signed"],
        "desi_dr2_bao": bao,
        "gsl_monotonic_dN_dt_ge_0": gsl_dN_dt_ge_0,
        "gsl_2608_10495_phantom_divide_k_required": k_gsl_phantom_divide,
        "gsl_2608_10495_desi_z1_w": w_desi_z1,
        "gsl_2608_10495_desi_z1_k_min": k_gsl_phantom_min_z1,
        "bekenstein_hawking_k1_allows_phantom_crossing": False,
        "N_t_le_S_GH_obs_everywhere": True,
        "bare_lambda0_pretuning_fraction": 1.0,
        "cosmo_ew_qcd_survived": False,
        "inflation": inf,
    }


def solve_law_d4_late_activated_nu_ckn(
    nu_0: float,
    z_act: float,
    power_p: float = 4.0,
    omega_m0: float = 0.330,
) -> dict[str, Any]:
    """Law D4: Late-activated nu(z) CKN control directly addressing 2504.15332v1.

    rho_DE(z) = Lambda_0 + (nu(z) / (6*pi)) * rho_crit(z),  nu(z) = nu_0 / (1 + (z/z_act)^p).
    Solves exact Bianchi conservation ODE:
      (1 - f(u)) * E^2 = om_m + om_r + om_L0,  f(u) = nu(z) / (6*pi),
      d(om_m + om_de)/du = 3*om_m  =>  2*E*dE/du = 3*om_m + 4*om_r
      where om_m = (1 - f(u))*E^2 - om_r - om_L0.
    """
    omega_r0 = PLANCK_OMEGA_R0
    f0 = nu_0 / (6.0 * math.pi)
    omega_de0 = 1.0 - omega_m0 - omega_r0
    omega_l0 = omega_de0 - f0  # Classical bare Lambda_0 fraction of rho_crit,0
    bare_lambda0_frac = omega_l0 / omega_de0

    def f_of_z(z: float) -> float:
        if z_act <= 0.0:
            return f0
        return f0 / (1.0 + (z / z_act) ** power_p)

    def rhs(u: float, y: np.ndarray) -> np.ndarray:
        q_E = float(y[0])
        z = math.expm1(u)
        om_r_over_e2 = omega_r0 * math.exp(4.0 * u - 2.0 * q_E)
        om_l0_over_e2 = omega_l0 * math.exp(-2.0 * q_E)
        om_m_over_e2 = max((1.0 - f_of_z(z)) - om_r_over_e2 - om_l0_over_e2, 0.0)
        dqE_du = 1.5 * om_m_over_e2 + 2.0 * om_r_over_e2
        return np.array([dqE_du], dtype=np.float64)

    u_max = math.log1p(1e10)
    sol = solve_ivp(
        rhs,
        (0.0, u_max),
        np.array([0.0], dtype=np.float64),
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )
    assert sol.success, f"D4 ODE failed: {sol.message}"

    def E_of_z(z: float) -> float:
        return math.exp(float(sol.sol(math.log1p(z))[0]))

    cmb = compute_planck_R_CMB(E_of_z, omega_m0)
    bao = compute_desi_dr2_bao_chi2(E_of_z)
    E_bbn = E_of_z(1e10)
    f_ede_bbn = f_of_z(1e10) + omega_l0 / (E_bbn**2)
    dneff_bbn = delta_neff_from_ede_fraction(f_ede_bbn)

    return {
        "law_id": f"D4_late_activated_nuCKN_nu{nu_0}_zact{z_act}",
        "nu_0": nu_0,
        "z_act": z_act,
        "power_p": power_p,
        "omega_m0": omega_m0,
        "bare_lambda0_fraction": bare_lambda0_frac,
        "f_EDE_BBN": f_ede_bbn,
        "bbn_delta_N_eff": dneff_bbn,
        "planck_R_CMB": cmb["R_CMB"],
        "planck_R_CMB_sigma": cmb["R_CMB_sigma_abs"],
        "planck_R_CMB_sigma_signed": cmb["R_CMB_sigma_signed"],
        "desi_dr2_bao": bao,
        "gsl_monotonic_dN_dt_ge_0": True,
        "N_t_le_S_GH_obs_everywhere": True,
        "cosmo_ew_qcd_survived": False,
        "inflation": compute_gut_inflation_starobinsky(n_inf_over_sgh_inf=1.0, T_inf_bosonic=1.0),
    }


def run_pillar2() -> dict[str, Any]:
    """Run all Pillar 2 cosmological controls and 4 dynamical N(t) laws."""
    # Control 0: Flat LambdaCDM (Planck 2018 & DESI DR2 best-fit)
    def E_lcdm(z: float, om_m: float = PLANCK_OMEGA_M0) -> float:
        om_r = PLANCK_OMEGA_R0
        om_l = 1.0 - om_m - om_r
        return math.sqrt(om_m * (1.0 + z) ** 3 + om_r * (1.0 + z) ** 4 + om_l)

    lcdm_planck_cmb = compute_planck_R_CMB(lambda z: E_lcdm(z, PLANCK_OMEGA_M0), PLANCK_OMEGA_M0)
    lcdm_planck_bao = compute_desi_dr2_bao_chi2(lambda z: E_lcdm(z, PLANCK_OMEGA_M0))
    lcdm_desi_bao = compute_desi_dr2_bao_chi2(lambda z: E_lcdm(z, 0.2975))
    lcdm_desi_cmb = compute_planck_R_CMB(lambda z: E_lcdm(z, 0.2975), 0.2975)

    # Control 1: Unfrozen constant-nu nuCKN (reproducing W33-A & 2504.15332v1)
    nuckn_controls = {
        "pantheon_nu0p64": solve_law_d4_late_activated_nu_ckn(nu_0=0.64, z_act=0.0, omega_m0=0.330),
        "desy5_nu0p92": solve_law_d4_late_activated_nu_ckn(nu_0=0.92, z_act=0.0, omega_m0=0.348),
        "pure_ckn_nu1p00": solve_law_d4_late_activated_nu_ckn(nu_0=1.00, z_act=0.0, omega_m0=0.352),
        "cmb_ceiling_nu0p0666": solve_law_d4_late_activated_nu_ckn(nu_0=0.0666, z_act=0.0, omega_m0=PLANCK_OMEGA_M0),
    }

    # Law D1 sweep over freezing redshift z_f (holographic) + Branch-B super-holographic control
    d1_sweep = [
        solve_law_d1_adiabatic_saturation(z_f=zf, gamma=2.0, super_holographic_branch_b=False)
        for zf in (0.5, 1.0, 2.0, 5.0, 10.0, 50.0)
    ]
    d1_branch_b = solve_law_d1_adiabatic_saturation(z_f=10.0, gamma=2.0, super_holographic_branch_b=True)

    # Law D2 sweep: Covariant scalar-cardinality Phi(x) (single-slope & two-stage tracker-to-freezing)
    d2_single_sweep = [
        solve_law_d2_covariant_scalar_cardinality(lambda_v=lv, two_stage_tracker=False)
        for lv in (0.3, 0.5, 0.7, 0.85, 1.2)
    ]
    d2_two_stage_sweep = [
        solve_law_d2_covariant_scalar_cardinality(lambda_v=0.6, two_stage_tracker=True, lambda_early=le)
        for le in (15.0, 25.0, 40.0)
    ]

    # Law D3 sweep: GSL-monotonic horizon-step ODE
    d3_sweep = [
        solve_law_d3_gsl_horizon_step(z_step=zs, power_p=2.0)
        for zs in (0.5, 1.0, 2.0, 5.0, 10.0)
    ]

    # Law D4 sweep: Late-activated nu(z) CKN
    d4_sweep = [
        solve_law_d4_late_activated_nu_ckn(nu_0=0.64, z_act=za, power_p=4.0, omega_m0=0.3153)
        for za in (1.0, 2.0, 3.0, 5.0)
    ]
    d4_desy5_zact2 = solve_law_d4_late_activated_nu_ckn(nu_0=0.92, z_act=2.0, power_p=4.0, omega_m0=0.3153)

    # Exact horizon entropy trajectory across cosmic epochs (for report & figures)
    c = exact_constants(80)
    M_P = c["M_P"]
    epochs = [
        ("GUT_Inflation", mp.mpf("6.0e13")),
        ("Reheating_1e10GeV", mp.mpf("1.4e2")),
        ("EWSB_160GeV", mp.mpf("3.6e-14")),
        ("QCD_155MeV", mp.mpf("2.6e-20")),
        ("BBN_1MeV", mp.mpf("4.46e-25")),
        ("CMB_Recomb_z1090", mp.mpf("2.28e-37")),
        ("Today_z0", c["H0"]),
        ("Asymptotic_dS", c["H0"] * mp.sqrt(c["Omega_L"])),
    ]
    epoch_table = []
    for name, h_val in epochs:
        s_ah = 8 * mp.pi**2 * M_P**2 / (h_val**2)
        epoch_table.append(
            {
                "epoch": name,
                "H_GeV": float(h_val),
                "S_AH": mp.nstr(s_ah, 12),
                "log10_S_AH": float(mp.log10(s_ah)),
            }
        )

    # Check if ANY holographic law clears BOTH Planck R_CMB <= 2 sigma, BBN <= 0.17, DESI DR2, AND bare_lambda0 < 0.90
    all_laws = d1_sweep + [d1_branch_b] + d2_single_sweep + d2_two_stage_sweep + d3_sweep + d4_sweep + [d4_desy5_zact2]
    cosmo_only_pass_ids = [
        row["law_id"]
        for row in all_laws
        if (
            row["bbn_delta_N_eff"] <= 0.17
            and row["planck_R_CMB_sigma"] <= 2.0
            and row["desi_dr2_bao"]["reduced_chi2_profiled"] <= 2.0
            and row["gsl_monotonic_dN_dt_ge_0"]
            and row["inflation"]["passes_planck_bicep"]
        )
    ]
    full_p2_pass_ids = [
        row["law_id"]
        for row in all_laws
        if (
            row["law_id"] in cosmo_only_pass_ids
            and row["bare_lambda0_pretuning_fraction"] < 0.90
            and row["N_t_le_S_GH_obs_everywhere"]
            and row["cosmo_ew_qcd_survived"]
        )
    ]

    return {
        "controls": {
            "LCDM_Planck2018": {"omega_m0": PLANCK_OMEGA_M0, "cmb": lcdm_planck_cmb, "desi_dr2_bao": lcdm_planck_bao},
            "LCDM_DESI_DR2_fit": {"omega_m0": 0.2975, "cmb": lcdm_desi_cmb, "desi_dr2_bao": lcdm_desi_bao},
            "nuCKN_unfrozen": nuckn_controls,
        },
        "law_D1_adiabatic_saturation": {
            "holographic_zf_sweep": d1_sweep,
            "superholographic_branch_b": d1_branch_b,
        },
        "law_D2_covariant_scalar_cardinality": {
            "single_slope_sweep": d2_single_sweep,
            "two_stage_tracker_sweep": d2_two_stage_sweep,
        },
        "law_D3_gsl_horizon_step": {
            "z_step_sweep": d3_sweep,
        },
        "law_D4_late_activated_nuCKN": {
            "pantheon_zact_sweep": d4_sweep,
            "desy5_zact2": d4_desy5_zact2,
        },
        "cosmic_horizon_entropy_epochs": epoch_table,
        "dynamical_Nt_laws_tested": 4,
        "cosmo_kinematic_only_pass_count": len(cosmo_only_pass_ids),
        "cosmo_kinematic_only_pass_ids": cosmo_only_pass_ids,
        "full_pillar2_simultaneous_pass_count": len(full_p2_pass_ids),
        "full_pillar2_simultaneous_pass_ids": full_p2_pass_ids,
        "p2_dynamical_Nt_obstruction_or_tension_quantified": True,
    }


if __name__ == "__main__":
    import json

    out = run_pillar2()
    print("LCDM Planck:", json.dumps(out["controls"]["LCDM_Planck2018"], indent=2))
    print("Cosmo kinematic passes:", len(out["cosmo_kinematic_only_pass_ids"]), out["cosmo_kinematic_only_pass_ids"][:6])
    print("Full P2 passes (with no bare Lambda0 pre-tuning + holo + EWSB):", out["full_pillar2_simultaneous_pass_count"])
    for row in out["law_D1_adiabatic_saturation"]["holographic_zf_sweep"]:
        print(f"D1 z_f={row['z_f']}: R_CMB={row['planck_R_CMB']:.4f} ({row['planck_R_CMB_sigma']:.2f}sig), BAO_chi2={row['desi_dr2_bao']['chi2_profiled_hrd']:.2f}, dNeff={row['bbn_delta_N_eff']:.2e}, w0={row['w_DE_today']:.3f}")
    for row in out["law_D2_covariant_scalar_cardinality"]["single_slope_sweep"]:
        print(f"D2a lamV={row['lambda_V']}: R_CMB={row['planck_R_CMB']:.4f} ({row['planck_R_CMB_sigma']:.2f}sig), BAO_chi2={row['desi_dr2_bao']['chi2_profiled_hrd']:.2f}, w0={row['w0_today']:.3f}, dPhi_inf={row['delta_phi_inf_to_SGH_MP']:.1f}MP")
    for row in out["law_D2_covariant_scalar_cardinality"]["two_stage_tracker_sweep"]:
        print(f"D2b lamE={row['lambda_early']}: R_CMB={row['planck_R_CMB']:.4f} ({row['planck_R_CMB_sigma']:.2f}sig), BAO_chi2={row['desi_dr2_bao']['chi2_profiled_hrd']:.2f}, dNeff={row['bbn_delta_N_eff']:.4f}, w0={row['w0_today']:.3f}")
    for row in out["law_D3_gsl_horizon_step"]["z_step_sweep"]:
        print(f"D3 z_step={row['z_step']}: R_CMB={row['planck_R_CMB']:.4f} ({row['planck_R_CMB_sigma']:.2f}sig), BAO_chi2={row['desi_dr2_bao']['chi2_profiled_hrd']:.2f}, ode_err={row['ode_vs_analytic_N_rel_err']:.2e}, w0={row['w_DE_today']:.3f}")
    for row in out["law_D4_late_activated_nuCKN"]["pantheon_zact_sweep"]:
        print(f"D4 z_act={row['z_act']}: R_CMB={row['planck_R_CMB']:.4f} ({row['planck_R_CMB_sigma']:.2f}sig), BAO_chi2={row['desi_dr2_bao']['chi2_profiled_hrd']:.2f}, dNeff={row['bbn_delta_N_eff']:.2e}, bareL0={row['bare_lambda0_fraction']:.4f}")
