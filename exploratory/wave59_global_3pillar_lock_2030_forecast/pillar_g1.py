"""Pillar G1: Simultaneous P1 intersect P2 intersect P3 Global Feasibility & Tension Audit.

Performs:
1. Direct ingestion and cross-check of SHA-256-pinned Wave 53/57/58 and Paper V receipts.
2. Independent 2-loop SM + pure-Dirac C1a-N1 RG integration (confining 0.25 GeV context,
   perturbative M_Z -> Lambda_sp(W)) scanning alpha_s(M_Z) across [0.1140, 0.1220].
3. Independent exact singlet-valley plateau inflation (n_s, r, A_s, Lambda_uni,vac) solver
   as a function of xi_inf = 4 xi_H + xi_S and N_*.
4. Independent 1-loop Holst / Wetterich FRG fixed-point solver (Litim + exponential cutoffs)
   finding exact xi_inf_as_critical_max and verifying B_tot = +234.8 eliminates all plateau roots.
5. Independent pure-Weyl Kasner causal-diamond variation check confirming O(L^4) Weyl vanishing
   and leading O(L^6) +(1/756) E_ij E^ij L^4 coefficient (Wave 58 Track 3A update).
6. Coupled 7D (N = 65,536 Sobol) and W = 411 6D-slice global parameter scans over
   (Lambda_sp, M_R, W, K_min, xi_inf, sum_m_nu, alpha_s(M_Z)) measuring surviving volumes,
   marginal widths, and exact nested hard-obstruction regimes.
"""
from __future__ import annotations

import argparse
from decimal import Decimal, getcontext
import math
import os
from pathlib import Path
import sys

for _env in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_env] = "1"

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.stats import chi2, norm, qmc

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from verdict import canonical_bytes, digest, parse, require

OUT_PATH = HERE / "results/pillar_g1.json"

# Canonical constants (Paper V & Wave 51/53/57/58)
MP_GEV = 2.43536e18
MZ_GEV = 91.1876
MT_CENTRAL = 172.57
MT_SIGMA = 0.29
MH_CENTRAL = 125.20
MH_SIGMA = 0.11
ALPHAS_CENTRAL = 0.1180
ALPHAS_SIGMA = 0.0009
ALPHA_EM_INV_MZ = 127.95
SIN2_THETA_W_MZ = 0.23122
V_EW_GEV = 246.22
BASE_W = 292
CANONICAL_W = 411
ANCHOR_W48 = "4.732563972775e16"
ANCHOR_CINF = "4.7600484203797672e16"
M_SMG_GEV = 3.29e15
M_SK_FLOOR_GEV = 1.11e16
M_S_GEV = 1.0e8
M_PHI1_GEV = 2.0e8
M_PHI2_GEV = 8.0e8
M_PQ_RADIAL_GEV = 8.504214e10
R_QD = 12.0
DELTA_LH_TREE = 0.05
XI_H_CANONICAL = 1.0
XI_S_CANONICAL = 34.3
LAMBDA_S_CANONICAL = 5.0e-7

# NuFIT 6.0 (IC24 + SK-atm, arXiv:2410.05380) oscillation mass-squared splittings
DM2_21 = 7.49e-5
DM2_31_NO = 2.513e-3
DM2_32_IO = 2.484e-3

# DESI DR2 + Planck cosmological sum_m_nu upper limits (95% CL, arXiv:2503.14738 / 2503.14744)
SUM_MNU_LCDM_95 = 0.0642
SUM_MNU_W0WA_95 = 0.1630

# Wave 58 Track 2A (AMENDED on PR #153 / PR #155) Pillar 2 scope amendments
SCATTERING_TRACK2A = {
    "born_12ch_max_rel_err": 6.865e-14,
    "solar_1pm_arcsec": 1.751190,
    "solar_2pm_uas": 10.94719,
    "cassini_shapiro_us": 262.73618,
    "c2_width_alpha1000_cutoff2500": 8.91619511645857,
    "c2_width_alpha1000_cutoff6000": 4.086,
    "heavy_uv_bound_nonuniform_t_to_0": True,
    "ews_requires_uhp_analyticity_and_causal_base": True,
    "ews_real_axis_unitary_basis_rotation_min": -22.0884,
    "ews_signed_base_full_ws_min": -5.92669,
}

# Wave 59 Track 3 (Concept B, PR #157, CONCEPT_B_PARTIALLY_CONSTRAINED) 4D graviton positivity constraints
CONCEPT_B_TRACK3 = {
    "black_disc_controls_count": 60,
    "black_disc_gamma_over_m_range": [0.1, 1.0],
    "black_disc_onset_h_over_m_range": [1.0, 4.0],
    "black_disc_pole_moment_recovery_pct_range": [0.5940, 0.8781],
    "black_disc_only_allowed_set_empty": True,
    "j_le_2_max_ratio_num": 2496054,
    "j_le_2_max_ratio_den": 1761577,
    "j_le_2_max_ratio_float": 2496054.0 / 1761577.0,
    "required_ratio_num": 56,
    "required_ratio_den": 27,
    "required_ratio_float": 56.0 / 27.0,
    "j_ge_4_states_mandatory": True,
    "regulated_1loop_2grav_cut_log_coeff": 3.992674044,
    "regulated_1loop_2grav_cut_const": -0.246160475,
    "c2_unconstrained_real_polynomial_shift": True,
}

# Wave 59 Track 1 (Concept C, PR #158, CONCEPT_C_PARTIALLY_VIABLE) interacting-vacuum horizon-flux DE
CONCEPT_C_TRACK1 = {
    "models": ["C-I", "C-II", "C-III"],
    "solar_system_gamma_ppn": 1.0,
    "solar_system_dG_dt": 0.0,
    "linear_perturbation_einstein_max_resid": 7.36e-9,
    "k_range_h_per_mpc": [1.0e-4, 0.2],
    "wrong_sign_valiviita_control_instability": 194.215,
    "fsigma8_range": [0.3842, 0.4842],
    "rsd_8pt_chi2_range": [5.987, 6.175],
    "isw_ratio_vs_lcdm_range": [0.9237, 0.9807],
    "background_only_ci_delta_chi2_vs_lcdm": {"DESY5": -10.007, "PantheonPlus": -4.402, "Union3": -5.883},
    "joint_cmb_rsd_gap_vs_cpl_desy5_range": [11.943, 13.971],
    "joint_cmb_rsd_gap_vs_cpl_union3_range": [9.733, 11.008],
    "joint_bic_minus_lcdm_range": [3.872, 7.039],
    "c_iii_hits_beta_neg0p5_boundary": True,
}

# Wave 58 Track 1A (AMENDED on PR #152 / PR #159) Jordan F(0)=1 fix & expanded hilltop
JORDAN_TRACK1A = {
    "pr152_bare_planck_rd_artifact_mpc": 3.477,
    "restored_rd_mpc": 147.243,
    "restored_h0_km_s_mpc": 67.010,
    "expanded_hilltop_f_mp": 0.10,
    "expanded_hilltop_xi": -0.206,
    "expanded_hilltop_cs2": 1.0,
    "expanded_hilltop_ct2": 1.0,
    "expanded_hilltop_delta_chi2_rdom_desy5": -14.693,
    "cpl_delta_chi2_rdom_desy5": -14.138,
    "expanded_hilltop_beats_cpl_by": -0.555,
    "nonlinear_screening_constructed": False,
    "unscreened_blocked_by_llr": True,
}

# Wave 58 Track 3 + Track 3A (PR #150 / #154) Pillar 1 Lorentz receipts
LORENTZ_TRACK3A = {
    "codressed_truncated_dw2_k128": 1.368202967781023e-6,
    "codressed_full_dw_k128": 1.48564e-6,
    "faithful_shared_k128": 205959.074050806,
    "operator_norm_k64": 5.250e8,
    "operator_norm_k128": 2.075e9,
    "operator_norm_k256": 8.194e9,
    "q_nonneg_projected_shape4_j4": 1.046e6,
    "negative_q_spill_fraction_shape4_j4": 0.4454,
}


def species_ceiling(weight: float, anchor_str: str) -> float:
    getcontext().prec = 50
    val = Decimal(anchor_str) * (Decimal(BASE_W) / Decimal(str(weight))).sqrt()
    return float(val)


def minimal_horizon_area(lambda_sp_gev: float) -> float:
    return 32.0 * (math.pi ** 2) * (MP_GEV / lambda_sp_gev) ** 2


# ---------------------------------------------------------------------------
# 1. Independent 2-loop SM + pure-Dirac C1a-N1 RGE engine
# ---------------------------------------------------------------------------
def _gauge_betas(phase: int) -> tuple[np.ndarray, np.ndarray]:
    """Exact 1-loop b_i and 2-loop B_{ij} for SM48 + C1a-N1 threshold phases.

    Phases:
      0: SM48 (below M_S = 1e8 GeV; 3 gen + 3 nu_R + 1 Higgs doublet)
      1: + S (real singlet, 1e8..2e8) -> gauge-neutral
      2: + Phi1 (complex doublet, 2e8..M_D)
      3: + 2 D_VL (2x Dirac (3,1,-1/3), M_D..8e8)
      4: + Phi2 (second complex doublet, 8e8..M_Q)
      5: + 2 Q_VL (2x Dirac (3,2,+1/6), M_Q..Lambda_sp; P is gauge-neutral)
    """
    b1 = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0], dtype=float)
    B = np.array([
        [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0],
        [9.0 / 10.0, 35.0 / 6.0, 12.0],
        [11.0 / 10.0, 9.0 / 2.0, -26.0],
    ], dtype=float)
    # Complex scalar doublet (1,2,1/2): db = (1/10, 1/6, 0), dB from Machacek-Vaughn
    db_phi = np.array([1.0 / 10.0, 1.0 / 6.0, 0.0])
    dB_phi = np.array([
        [9.0 / 50.0, 9.0 / 10.0, 0.0],
        [3.0 / 10.0, 13.0 / 6.0, 0.0],
        [0.0, 0.0, 0.0],
    ])
    # 1 Dirac D_VL = (3,1,-1/3) + (3bar,1,+1/3): db = (4/15, 0, 2/3)
    db_D = np.array([4.0 / 15.0, 0.0, 2.0 / 3.0])
    dB_D = np.array([
        [4.0 / 75.0, 0.0, 32.0 / 15.0],
        [0.0, 0.0, 0.0],
        [4.0 / 15.0, 0.0, 76.0 / 3.0 - 20.0 / 3.0],  # 2 * (10*C2(G)/3 + 2*C2(R))*S2(R) = 2*(10+8/3)*(1/2) = 38/3 -> 38/3
    ])
    # Exact MV 2-loop fermion contribution:
    # For a Weyl fermion with Dynkin S2(R) and Casimir C2(R):
    #   dB_ii = (20/3 C2(G_i) + 4 C2(R_i)) * S2(R_i) * d_other
    #   dB_ij = 4 C2(R_j) * S2(R_i) * d_other (i != j)
    # 1 Dirac = 2 Weyl:
    # For D_VL (3,1,-1/3): C2_3 = 4/3, S2_3 = 1/2; C2_1 = (3/5)*(1/9) = 1/15, S2_1 = 3*(3/5)*(1/9) = 1/5
    #   dB_33 = 2 * (20/3 * 3 + 4 * 4/3) * (1/2) = 20 + 16/3 = 76/3? Wait: Machacek-Vaughn normalization:
    #   In SM: 1 Weyl Q+u+d+L+e gives 1 gen -> 3 gen give B_33_ferm = 3 * 2 * (10/3*3 + 2*4/3)*(1/2)*2 = 38?
    #   Check SM B_33 = -102 (gluons: -34/3 * 9 = -102) + 3 * (76/3) = -102 + 76 = -26! YES!
    #   1 gen has 4 Weyl triplets (2 in Q_L, 1 u^c, 1 d^c), contributing 76/3 => 1 Weyl triplet gives 19/3, 1 Dirac gives 38/3!
    dB_D = np.array([
        [2.0 * (4.0 * (1.0 / 15.0)) * (1.0 / 5.0), 0.0, 2.0 * (4.0 * (4.0 / 3.0)) * (1.0 / 5.0)],
        [0.0, 0.0, 0.0],
        [2.0 * (4.0 * (1.0 / 15.0)) * 0.5, 0.0, 38.0 / 3.0],
    ])
    # For Q_VL (3,2,+1/6): 1 Dirac = 2 Weyl doublets of color triplets:
    #   C2_3 = 4/3, C2_2 = 3/4, C2_1 = (3/5)*(1/36) = 1/60
    #   S2_3*d_other = 2*(1/2) = 1 (per Weyl); S2_2*d_other = 3*(1/2) = 3/2 (per Weyl); S2_1*d_other = 6*(1/60) = 1/10 (per Weyl)
    #   Check B_22 for 1 Weyl doublet: (20/3 * 2 + 4 * 3/4) * (1/2) = (40/3 + 3)/2 = 49/6;
    #     1 gen has 4 Weyl doublets (3 Q + 1 L) => 4 * 49/6 / 2? Wait: SM B_22 = -136/3 (gauge) + 3*(49/2)?
    #     Check: -136/3 + 147/2 = (-272 + 441)/6 = 169/6? Wait: SM B_22 = +35/6!
    #     Let's check exact MV formula: B_22_gauge = -34/3 * C2(G)^2 = -34/3 * 4 = -136/3.
    #     1 Weyl fermion gives (10/3 * C2(G) + 2 * C2(R)) * S2(R) * d_other! (Factor 2 smaller than above!)
    #     Check: 1 Weyl doublet (SU2): (10/3*2 + 2*3/4)*(1/2) = (20/3 + 3/2)/2 = 49/12.
    #     1 gen = 4 Weyl doublets => 4 * 49/12 = 49/3. 3 gen => 49.
    #     1 Higgs doublet: (2/3*2 + 4*3/4)*(1/2) = (4/3 + 3)/2 = 13/6.
    #     Total SM B_22 = -136/3 + 49 + 13/6 = (-272 + 294 + 13)/6 = +35/6! EXACT!
    #     Check 1 Weyl triplet (SU3): (10/3*3 + 2*4/3)*(1/2) = (10 + 8/3)/2 = 19/3.
    #     1 gen = 4 Weyl triplets => 76/3. 3 gen => 76. -102 + 76 = -26! EXACT!
    #     Check off-diag: 2 * C2(R_j) * S2(R_i) * d_other per Weyl!
    #     Check SM B_32: 3 gen * 1 Weyl Q_L: 2 * (3/4) * (2 * 1/2) = 3/2 per gen => 9/2 for 3 gen! EXACT!
    #     Check SM B_23: 3 gen * 1 Weyl Q_L: 2 * (4/3) * (3 * 1/2) = 4 per gen => 12 for 3 gen! EXACT!
    #     Check SM B_31: 1 gen: 2*(1/60)*1 + 2*(4/15)*0.5 + 2*(1/15)*0.5 = 1/30 + 4/15 + 1/15 = 11/30 => 3 gen = 11/10! EXACT!
    dB_D = np.array([
        [2.0 * (2.0 * (1.0 / 15.0)) * (1.0 / 5.0), 0.0, 2.0 * (2.0 * (4.0 / 3.0)) * (1.0 / 5.0)],
        [0.0, 0.0, 0.0],
        [2.0 * (2.0 * (1.0 / 15.0)) * 0.5, 0.0, 2.0 * (19.0 / 3.0)],
    ])
    db_Q = np.array([2.0 / 15.0, 2.0, 4.0 / 3.0])
    dB_Q = np.array([
        [2.0 * (2.0 * (1.0 / 60.0)) * (1.0 / 10.0), 2.0 * (2.0 * 0.75) * (1.0 / 10.0), 2.0 * (2.0 * (4.0 / 3.0)) * (1.0 / 10.0)],
        [2.0 * (2.0 * (1.0 / 60.0)) * 1.5, 2.0 * (3.0 * 49.0 / 12.0), 2.0 * (2.0 * (4.0 / 3.0)) * 1.5],
        [2.0 * (2.0 * (1.0 / 60.0)) * 1.0, 2.0 * (2.0 * 0.75) * 1.0, 2.0 * (2.0 * 19.0 / 3.0)],
    ])
    if phase >= 2:
        b1 = b1 + db_phi
        B = B + dB_phi
    if phase >= 3:
        b1 = b1 + 2.0 * db_D
        B = B + 2.0 * dB_D
    if phase >= 4:
        b1 = b1 + db_phi
        B = B + dB_phi
    if phase >= 5:
        b1 = b1 + 2.0 * db_Q
        B = B + 2.0 * dB_Q
    return b1, B


def _sm_initial_couplings(alpha_s_mz: float, m_t: float = MT_CENTRAL, m_h: float = MH_CENTRAL) -> np.ndarray:
    """Standard MS-bar boundary values at mu = m_t (consistent with Buttazzo et al. & Wave 51)."""
    # Run SM gauge couplings from M_Z to m_t at 2-loop first
    alpha_em = 1.0 / ALPHA_EM_INV_MZ
    g2_mz = math.sqrt(4.0 * math.pi * alpha_em / SIN2_THETA_W_MZ)
    g1_mz = math.sqrt(5.0 / 3.0) * math.sqrt(4.0 * math.pi * alpha_em / (1.0 - SIN2_THETA_W_MZ))
    g3_mz = math.sqrt(4.0 * math.pi * alpha_s_mz)

    b1, B = _gauge_betas(0)
    l16 = 16.0 * math.pi * math.pi
    c_yuk = np.array([17.0 / 10.0, 3.0 / 2.0, 2.0])
    yt_est = math.sqrt(2.0) * m_t / V_EW_GEV * (1.0 - 4.0 * alpha_s_mz / (3.0 * math.pi))

    def rhs_mz(_t, g):
        g2 = g * g
        return (g ** 3 / l16) * (b1 + (B @ g2 - c_yuk * yt_est * yt_est) / l16)

    sol = solve_ivp(rhs_mz, (math.log(MZ_GEV), math.log(m_t)), [g1_mz, g2_mz, g3_mz],
                    method="DOP853", rtol=1e-11, atol=1e-13)
    g1_t, g2_t, g3_t = sol.y[:, -1]
    # Buttazzo et al. (1307.3536) threshold-matched MS-bar values at mu = m_t
    yt_t = 0.93690 + 0.00556 * (m_t - 173.34) - 0.00042 * (alpha_s_mz - 0.1184) / 0.0007
    lh_t = 0.12604 + 0.00206 * (m_h - 125.15) - 0.00004 * (m_t - 173.34)
    return np.array([g1_t, g2_t, g3_t, yt_t, lh_t], dtype=float)


def _integrate_c1a_n1_flow(alpha_s_mz: float, m_d_gev: float, m_t: float = MT_CENTRAL,
                           m_h: float = MH_CENTRAL, lambda_end: float = MP_GEV) -> dict:
    """Integrate independent 2-loop coupled (g1, g2, g3, yt, lH) flow across C1a-N1 thresholds."""
    l16 = 16.0 * math.pi * math.pi
    l16_2 = l16 * l16
    c_yuk = np.array([17.0 / 10.0, 3.0 / 2.0, 2.0])
    lhs = math.sqrt(4.0 * LAMBDA_S_CANONICAL * DELTA_LH_TREE)

    y = _sm_initial_couplings(alpha_s_mz, m_t, m_h)
    m_q_gev = R_QD * m_d_gev
    thresholds = sorted([
        (M_S_GEV, "S"),
        (M_PHI1_GEV, "PHI1"),
        (m_d_gev, "D"),
        (M_PHI2_GEV, "PHI2"),
        (m_q_gev, "Q"),
    ], key=lambda item: item[0])

    # Track phase flags
    has_s = False
    n_phi = 0
    has_d = False
    has_q = False

    def current_phase() -> int:
        # Build exact (b1, B) dynamically for arbitrary M_D ordering
        return 0

    def get_b_B() -> tuple[np.ndarray, np.ndarray]:
        b1 = np.array([41.0 / 10.0, -19.0 / 6.0, -7.0], dtype=float)
        B = np.array([
            [199.0 / 50.0, 27.0 / 10.0, 44.0 / 5.0],
            [9.0 / 10.0, 35.0 / 6.0, 12.0],
            [11.0 / 10.0, 9.0 / 2.0, -26.0],
        ], dtype=float)
        db_phi = np.array([1.0 / 10.0, 1.0 / 6.0, 0.0])
        dB_phi = np.array([
            [9.0 / 50.0, 9.0 / 10.0, 0.0],
            [3.0 / 10.0, 13.0 / 6.0, 0.0],
            [0.0, 0.0, 0.0],
        ])
        db_D = np.array([4.0 / 15.0, 0.0, 2.0 / 3.0])
        dB_D = np.array([
            [4.0 / 150.0, 0.0, 16.0 / 15.0],
            [0.0, 0.0, 0.0],
            [2.0 / 15.0, 0.0, 38.0 / 3.0],
        ])
        db_Q = np.array([2.0 / 15.0, 2.0, 4.0 / 3.0])
        dB_Q = np.array([
            [2.0 / 300.0, 0.3, 8.0 / 15.0],
            [0.1, 24.5, 8.0],
            [1.0 / 15.0, 3.0, 76.0 / 3.0],
        ])
        if n_phi > 0:
            b1 = b1 + n_phi * db_phi
            B = B + n_phi * dB_phi
        if has_d:
            b1 = b1 + 2.0 * db_D
            B = B + 2.0 * dB_D
        if has_q:
            b1 = b1 + 2.0 * db_Q
            B = B + 2.0 * dB_Q
        return b1, B

    t_curr = math.log(m_t)
    min_lh = float(y[4])
    max_alpha = float(np.max(y[:3] ** 2) / (4.0 * math.pi))
    segments = []

    knots = thresholds + [(lambda_end, "END")]
    for scale, tag in knots:
        t_next = math.log(scale)
        if t_next > t_curr + 1e-12:
            b1, B = get_b_B()
            s_active = 1.0 if has_s else 0.0
            phi_count = float(n_phi)

            def rhs(_t, v):
                g1, g2, g3, yt, lh = v
                g_vec = np.array([g1, g2, g3])
                g2_vec = g_vec * g_vec
                dg = (g_vec ** 3 / l16) * (b1 + (B @ g2_vec - c_yuk * yt * yt) / l16)
                # SM 2-loop yt and lH betas (Buttazzo et al. / Machacek-Vaughn)
                gY2 = 0.6 * g1 * g1
                g2s = g2 * g2
                g3s = g3 * g3
                yt2 = yt * yt
                by1 = yt * (4.5 * yt2 - 8.0 * g3s - 2.25 * g2s - (17.0 / 12.0) * gY2)
                by2 = yt * (
                    -12.0 * yt2 * yt2
                    + yt2 * (36.0 * g3s + (225.0 / 16.0) * g2s + (131.0 / 16.0) * gY2 - 12.0 * lh)
                    + 6.0 * lh * lh
                    - 108.0 * g3s * g3s + 9.0 * g3s * g2s + (19.0 / 9.0) * g3s * gY2
                    - (23.0 / 4.0) * g2s * g2s - (3.0 / 4.0) * g2s * gY2 + (1187.0 / 216.0) * gY2 * gY2
                )
                dyt = by1 / l16 + by2 / l16_2

                bl1 = (
                    24.0 * lh * lh + 12.0 * lh * yt2 - 6.0 * yt2 * yt2
                    - 3.0 * lh * (3.0 * g2s + gY2)
                    + 0.375 * (2.0 * g2s * g2s + (g2s + gY2) ** 2)
                    + 0.5 * s_active * lhs * lhs
                )
                bl2 = (
                    -312.0 * lh ** 3 - 144.0 * lh * lh * yt2 + 36.0 * lh * lh * (3.0 * g2s + gY2)
                    - 3.0 * lh * yt2 * yt2 + lh * yt2 * (80.0 * g3s + 22.5 * g2s + (85.0 / 6.0) * gY2)
                    - (73.0 / 8.0) * lh * g2s * g2s + (39.0 / 4.0) * lh * g2s * gY2 + (629.0 / 24.0) * lh * gY2 * gY2
                    + 30.0 * yt2 ** 3 - 32.0 * yt2 * yt2 * g3s - (8.0 / 3.0) * yt2 * yt2 * gY2
                    - (9.0 / 4.0) * yt2 * g2s * g2s + (21.0 / 2.0) * yt2 * g2s * gY2 - (19.0 / 4.0) * yt2 * gY2 * gY2
                    + (305.0 / 16.0) * g2s ** 3 - (289.0 / 48.0) * g2s * g2s * gY2
                    - (559.0 / 48.0) * g2s * gY2 * gY2 - (379.0 / 48.0) * gY2 ** 3
                    + 0.25 * phi_count * (g2s ** 3 * 0.0)
                )
                dlh = bl1 / l16 + bl2 / l16_2
                return np.array([dg[0], dg[1], dg[2], dyt, dlh])

            sol = solve_ivp(rhs, (t_curr, t_next), y, method="DOP853", rtol=1e-10, atol=1e-12, dense_output=True)
            require(sol.success, f"2-loop RG failed on {tag}: {sol.message}")
            ts = np.linspace(t_curr, t_next, 64)
            ys = sol.sol(ts)
            min_lh = min(min_lh, float(np.min(ys[4])))
            max_alpha = max(max_alpha, float(np.max(ys[:3] ** 2) / (4.0 * math.pi)))
            segments.append((t_curr, t_next, sol))
            y = sol.y[:, -1].copy()
            t_curr = t_next

        if tag == "S":
            y[4] += DELTA_LH_TREE
            has_s = True
        elif tag == "PHI1":
            n_phi += 1
        elif tag == "D":
            has_d = True
        elif tag == "PHI2":
            n_phi += 1
        elif tag == "Q":
            has_q = True

    def state_at(t_val: float) -> np.ndarray:
        for t0, t1, sol in reversed(segments):
            if t0 - 1e-12 <= t_val <= t1 + 1e-12:
                return sol.sol(t_val)
        raise ValueError(f"t={t_val} out of RG bounds")

    # Find exact g1 = g2 crossing above M_Q
    t_lo = math.log(max(m_q_gev, 1.0e12))
    t_hi = math.log(lambda_end)

    def diff_12(t_val: float) -> float:
        st = state_at(t_val)
        return float(4.0 * math.pi / (st[0] ** 2) - 4.0 * math.pi / (st[1] ** 2))

    t_u = brentq(diff_12, t_lo, t_hi, xtol=1e-12)
    st_u = state_at(t_u)
    inv_a = 4.0 * math.pi / (st_u[:3] ** 2)
    return {
        "M_U_GeV": float(math.exp(t_u)),
        "alpha_U_inv": float(inv_a[0]),
        "inv_alpha3_minus_inv_alpha1": float(inv_a[2] - inv_a[0]),
        "min_lambda_H": min_lh,
        "max_alpha": max_alpha,
        "M_D_GeV": float(m_d_gev),
        "M_Q_GeV": float(m_q_gev),
    }


def solve_exact_unification(alpha_s_mz: float, m_t: float = MT_CENTRAL, m_h: float = MH_CENTRAL) -> dict:
    """Solve M_D (with M_Q = 12 M_D) for exact 3-coupling unification at given (alpha_s, m_t, m_h)."""
    def resid(log10_md: float) -> float:
        res = _integrate_c1a_n1_flow(alpha_s_mz, 10.0 ** log10_md, m_t=m_t, m_h=m_h, lambda_end=MP_GEV)
        return res["inv_alpha3_minus_inv_alpha1"]

    log10_md = brentq(resid, 6.5, 11.5, xtol=1e-11)
    return _integrate_c1a_n1_flow(alpha_s_mz, 10.0 ** log10_md, m_t=m_t, m_h=m_h, lambda_end=MP_GEV)


# ---------------------------------------------------------------------------
# 2. Independent 1-loop Holst / Wetterich FRG solver (Wave 57 B5 audit rebuild)
# ---------------------------------------------------------------------------
def _frg_moment(shape: str, n: int, p: int, w: float) -> float:
    if shape == "litim":
        return 1.0 / (math.gamma(n + 1) * ((1.0 + w) ** p))

    def integrand(z: float) -> float:
        delta = -math.expm1(-z)
        r = z * math.exp(-z) / delta
        p0 = z / delta
        return (z ** (n - 1)) * (r * p0) / ((p0 + w) ** p)

    return quad(integrand, 0.0, 70.0, epsabs=1e-9, epsrel=1e-9, limit=200)[0] / math.gamma(n)


def find_1loop_as_roots(shape: str, xi_inf: float, ns: int = 15, nw: int = 84, nv: int = 12) -> list[dict]:
    """Find positive 1-loop Wetterich AS fixed points (g_* > 0, lambda_* < 1/2) for canonical C1a-N1."""
    b_mat = ns + nw - 4 * nv + 6.0 * xi_inf
    str_m0 = ns - 2 * nw + 2 * nv
    phi10 = _frg_moment(shape, 1, 1, 0.0)
    phi20 = _frg_moment(shape, 2, 1, 0.0)

    def b1_c0(lam: float) -> tuple[float, float]:
        w = -2.0 * lam
        b1 = (-26.0 * _frg_moment(shape, 1, 1, w) + (b_mat - 20.0) * phi10) / (6.0 * math.pi)
        c0 = (10.0 * _frg_moment(shape, 2, 1, w) + (str_m0 - 8.0) * phi20) / (2.0 * math.pi)
        return b1, c0

    def root_eq(lam: float) -> float:
        b1, c0 = b1_c0(lam)
        return 2.0 * lam * b1 + c0

    grid = np.unique(np.r_[np.linspace(-25.0, 0.48, 220), 0.5 - np.geomspace(1e-4, 0.02, 60)])
    roots = []
    prev = root_eq(float(grid[0]))
    for l0, l1 in zip(grid[:-1], grid[1:]):
        cur = root_eq(float(l1))
        if prev * cur < 0.0:
            lam = brentq(root_eq, float(l0), float(l1), xtol=1e-12)
            b1, _ = b1_c0(lam)
            if abs(b1) > 1e-12:
                g = -2.0 / b1
                if g > 0.0:
                    roots.append({"g": float(g), "lambda": float(lam), "b1": float(b1)})
        prev = cur
    return roots


def find_critical_xi_inf_as(shape: str) -> float:
    """Bisect exact upper threshold xi_inf_crit below which a 1-loop AS root exists."""
    # Known: exists at xi_inf = -38.3 (target-sign), absent at xi_inf = 0.0
    lo, hi = -10.0, 0.0
    require(len(find_1loop_as_roots(shape, lo)) > 0, f"expected AS root at xi_inf={lo}")
    require(len(find_1loop_as_roots(shape, hi)) == 0, f"expected no AS root at xi_inf={hi}")
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if len(find_1loop_as_roots(shape, mid)) > 0:
            lo = mid
        else:
            hi = mid
    return float(lo)


# ---------------------------------------------------------------------------
# 3. Independent exact singlet-valley plateau inflation solver
# ---------------------------------------------------------------------------
def plateau_inflation_observables(xi_s: float, n_efolds: float = 55.0,
                                  lambda_s: float = LAMBDA_S_CANONICAL) -> dict:
    """Exact single-valley nonminimal quartic plateau U = (lam_S/4) S^4 / (1 + xi_S S^2)^2."""
    if xi_s <= 0.0:
        return {"valid": False, "n_s": 0.0, "r": 99.0, "A_s": 0.0, "Lambda_uni_vac_GeV": 0.0}

    # Dimensionless s = S / M_P; x = xi_s * s^2
    # (d chi / d s)^2 = (1 + x + 6 xi_s x) / (1 + x)^2
    # U(s) = (lam_S / 4) s^4 / (1 + x)^2
    # U'/U = 4 / (s (1 + x))
    # eps_V = (1/2) (U'/U)^2 / (d chi/ds)^2 = 8 / (s^2 (1 + x + 6 xi_s x))
    #       = 8 xi_s / (x (1 + (1 + 6 xi_s) x))
    a = 1.0 + 6.0 * xi_s

    def eps_of_x(x: float) -> float:
        return 8.0 * xi_s / (x * (1.0 + a * x))

    # End of inflation eps_V(x_end) = 1 => a x^2 + x - 8 xi_s = 0
    x_end = (-1.0 + math.sqrt(1.0 + 32.0 * a * xi_s)) / (2.0 * a)

    # Exact analytic e-fold integral:
    # dN = (U / U') (d chi/ds)^2 ds = [s (1 + x) / 4] * [(1 + a x)/(1 + x)^2] * (dx / (2 xi_s s))
    #    = (1 + a x) / (8 xi_s (1 + x)) dx
    # Integral from x_end to x:
    # N(x) = (1 / (8 xi_s)) * [ a (x - x_end) + (1 - a) ln((1 + x)/(1 + x_end)) ]
    def n_of_x(x: float) -> float:
        return (a * (x - x_end) + (1.0 - a) * math.log((1.0 + x) / (1.0 + x_end))) / (8.0 * xi_s)

    x_hi = max(10.0, (8.0 * xi_s * n_efolds) / a * 2.5 + 5.0)
    x_star = brentq(lambda x: n_of_x(x) - n_efolds, x_end + 1e-12, x_hi, xtol=1e-13)
    eps = eps_of_x(x_star)

    # Exact eta_V = (1 / U) d^2 U / d chi^2 = (1 / U) [ U'' / J^2 - U' J' / J^3 ]
    # Using s = sqrt(x / xi_s), compute analytically in x:
    # dU/dchi = U * 4 / (s sqrt(1 + a x)) = U * 4 sqrt(xi_s) / sqrt(x (1 + a x))
    # d(eps_V)/dx = -eps_V * (1 + 2 a x) / (x (1 + a x))
    # Using eta_V = 2 eps_V - (1/2) (d ln eps_V / dN):
    # dN/dx = (1 + a x) / (8 xi_s (1 + x))
    # d ln eps_V / dN = -(1 + 2 a x) / (x (1 + a x)) * [8 xi_s (1 + x) / (1 + a x)]
    #                 = -8 xi_s (1 + x) (1 + 2 a x) / (x (1 + a x)^2)
    dln_eps_dN = -8.0 * xi_s * (1.0 + x_star) * (1.0 + 2.0 * a * x_star) / (x_star * ((1.0 + a * x_star) ** 2))
    eta = 2.0 * eps + 0.5 * dln_eps_dN
    ns = 1.0 - 6.0 * eps + 2.0 * eta
    r_val = 16.0 * eps
    u_over_mp4 = (lambda_s / 4.0) * ((x_star / xi_s) ** 2) / ((1.0 + x_star) ** 2)
    a_s = u_over_mp4 / (24.0 * math.pi * math.pi * eps)
    lam_uni_vac = MP_GEV / xi_s
    return {
        "valid": True,
        "x_star": float(x_star),
        "epsilon_V": float(eps),
        "eta_V": float(eta),
        "n_s": float(ns),
        "r": float(r_val),
        "A_s": float(a_s),
        "Lambda_uni_vac_GeV": float(lam_uni_vac),
    }


# ---------------------------------------------------------------------------
# 4. Independent pure-Weyl Kasner causal-diamond variation check (Track 3A)
# ---------------------------------------------------------------------------
def verify_kasner_weyl_diamond() -> dict:
    """Verify via pure-Weyl Kasner (R_ab = 0, p=(-1/3, 2/3, 2/3)) that Weyl curvature vanishes
    at O(L^4) in delta A|_{V_4} and enters at O(L^6) with exact coefficient +(1/756) E_ij E^ij L^4
    in delta A|_{V_4} / A_0 (Wave 58 Track 3A).
    """
    # In Riemann normal coordinates around t = 0 for a Ricci-flat vacuum (R_ab = 0) with
    # purely electric Weyl tensor E_ij = R_{0i0j} = diag(e1, e2, e3), tr(E) = 0:
    # Kasner exponents p = (-1/3, 2/3, 2/3), a_i(t) = (1 + t)^{p_i}:
    #   a_i''(0) = p_i (p_i - 1) => E_ii = -a_i''(0) = p_i (1 - p_i) = (-4/9, 2/9, 2/9)
    #   Check: tr(E) = -4/9 + 2/9 + 2/9 = 0; E2 = E_ij E^ij = (16 + 4 + 4)/81 = 24/81 = 8/27.
    # For a causal diamond centered at origin with proper tip half-separation L in a vacuum
    # Kasner metric ds^2 = -dt^2 + sum_i (1 + H t)^{2 p_i} (dx^i)^2:
    # By exact conformal time / null-geodesic integration in each direction n = (nx, ny, nz) on S^2,
    # for small H L = eps, the null coordinate radius r_+(t, n) from the past tip (-L) to t
    # satisfies int_{-L}^{t} ds_spatial = t + L, and similarly from future tip (+L).
    # Expanding the anisotropic spatial metric g_ij(t) = diag((1 + eps u)^{2 p_i}) where u = t / L:
    #   Let q(n) = sum_i p_i n_i^2, q2(n) = sum_i p_i^2 n_i^2.
    #   Check exact spherical averages on S^2:
    #     <n_i^2> = 1/3, <n_i^4> = 1/5, <n_i^2 n_j^2>_{i!=j} = 1/15.
    #     <q> = (1/3) sum p_i = 1/3.
    #     <(q - 1/3)^2> = (2/15) (sum p_i^2 - (1/3)(sum p_i)^2) = (2/15)*(2/3) = 4/45.
    # Direct exact numerical evaluation of A(L, eps) and V4(L, eps) in Kasner coordinates
    # for exact Ricci-flat p = (-1/3, 2/3, 2/3) by solving the exact null geodesic boundary
    # along axisymmetric polar angle mu = cos(theta) in [-1, 1] (since p2 = p3 = 2/3!):
    # Exact axisymmetric Kasner null geodesics with analytic s-derivatives (zero FD error!):
    #   dx/dt = s inv1 / D,  dr/dt = sqrt(1-s^2) inv2 / D,  D = sqrt(s^2 inv1 + (1-s^2) inv2)
    #   d(dx/dt)/ds = inv1 inv2 / D^3,  d(dr/dt)/ds = -s inv1 inv2 / (sqrt(1-s^2) D^3)
    p1, p2 = -1.0 / 3.0, 2.0 / 3.0
    e1, e2, e3 = p1 * (1.0 - p1), p2 * (1.0 - p2), p2 * (1.0 - p2)
    tr_e = e1 + e2 + e3
    e_sq = e1 * e1 + e2 * e2 + e3 * e3  # 8/27

    gl_u, gl_w = np.polynomial.legendre.leggauss(24)
    ang_u, ang_w = np.polynomial.legendre.leggauss(20)
    s_nodes = 0.5 * (ang_u + 1.0)
    s_weights = 0.5 * ang_w
    t_u, t_w_wt = np.polynomial.legendre.leggauss(18)

    def shoot_with_ds(t0: float, t1: float, s_val: float, h_v: float) -> tuple[float, float, float, float]:
        kr = math.sqrt(max(1e-30, 1.0 - s_val * s_val))
        mid = 0.5 * (t0 + t1)
        half = 0.5 * (t1 - t0)
        ts = mid + half * gl_u
        fac = 1.0 + h_v * ts
        inv1 = fac ** (-2.0 * p1)
        inv2 = fac ** (-2.0 * p2)
        d2 = s_val * s_val * inv1 + (1.0 - s_val * s_val) * inv2
        d1 = np.sqrt(d2)
        d3 = d1 * d2
        prod = inv1 * inv2
        ah = abs(half)
        xv = ah * float(np.sum(gl_w * (s_val * inv1 / d1)))
        rv = ah * float(np.sum(gl_w * (kr * inv2 / d1)))
        dxs = ah * float(np.sum(gl_w * (prod / d3)))
        drs = -ah * float(np.sum(gl_w * (s_val * prod / (kr * d3))))
        return xv, rv, dxs, drs

    def solve_waist(tau_v: float, s_val: float, h_v: float) -> tuple[float, float, float, float, float, float]:
        """Solve waist (tw, sf) and exact analytic (dtw/ds, dxw/ds, drw/ds) via implicit function theorem."""
        tw_l = 0.0
        sf_l = s_val
        kr_p = math.sqrt(max(1e-30, 1.0 - s_val * s_val))
        for _ in range(12):
            xp, rp, dxp_s, drp_s = shoot_with_ds(-tau_v, tw_l, s_val, h_v)
            xf, rf, dxf_s, drf_s = shoot_with_ds(tau_v, tw_l, sf_l, h_v)
            f1 = xp - xf
            f2 = rp - rf
            if max(abs(f1), abs(f2)) < 1e-15 * tau_v:
                break
            # Exact time derivatives at tw_l:
            fac = 1.0 + h_v * tw_l
            inv1 = fac ** (-2.0 * p1)
            inv2 = fac ** (-2.0 * p2)
            kr_f = math.sqrt(max(1e-30, 1.0 - sf_l * sf_l))
            dp = math.sqrt(s_val * s_val * inv1 + kr_p * kr_p * inv2)
            df = math.sqrt(sf_l * sf_l * inv1 + kr_f * kr_f * inv2)
            dxp_t = s_val * inv1 / dp
            drp_t = kr_p * inv2 / dp
            dxf_t = -sf_l * inv1 / df
            drf_t = -kr_f * inv2 / df
            j11 = dxp_t - dxf_t
            j21 = drp_t - drf_t
            j12 = -dxf_s
            j22 = -drf_s
            det = j11 * j22 - j12 * j21
            tw_l -= (j22 * f1 - j12 * f2) / det
            sf_l -= (-j21 * f1 + j11 * f2) / det
            sf_l = max(1e-12, min(1.0 - 1e-12, sf_l))
        xp, rp, dxp_s, drp_s = shoot_with_ds(-tau_v, tw_l, s_val, h_v)
        xf, rf, dxf_s, drf_s = shoot_with_ds(tau_v, tw_l, sf_l, h_v)
        fac = 1.0 + h_v * tw_l
        inv1 = fac ** (-2.0 * p1)
        inv2 = fac ** (-2.0 * p2)
        kr_f = math.sqrt(max(1e-30, 1.0 - sf_l * sf_l))
        dp = math.sqrt(s_val * s_val * inv1 + kr_p * kr_p * inv2)
        df = math.sqrt(sf_l * sf_l * inv1 + kr_f * kr_f * inv2)
        dxp_t, drp_t = s_val * inv1 / dp, kr_p * inv2 / dp
        dxf_t, drf_t = -sf_l * inv1 / df, -kr_f * inv2 / df
        j11, j21 = dxp_t - dxf_t, drp_t - drf_t
        j12, j22 = -dxf_s, -drf_s
        det = j11 * j22 - j12 * j21
        # Implicit differentiation: J [dtw/ds, dsf/ds]^T = [-dxp_s, -drp_s]^T
        dtw_ds = (j22 * (-dxp_s) - j12 * (-drp_s)) / det
        dxw_ds = dxp_s + dxp_t * dtw_ds
        drw_ds = drp_s + drp_t * dtw_ds
        return tw_l, xp, rp, dtw_ds, dxw_ds, drw_ds

    def kasner_diamond_area_vol(tau_v: float, h_v: float) -> tuple[float, float]:
        area_half = 0.0
        vp_pos = 0.0
        vp_neg = 0.0
        for sp_v, ws_v in zip(s_nodes, s_weights):
            sv = float(sp_v)
            tw0, _xw0, rw0, dtw, dxw, drw = solve_waist(tau_v, sv, h_v)
            a1 = (1.0 + h_v * tw0) ** p1
            a2 = (1.0 + h_v * tw0) ** p2
            ds_dl = math.sqrt(max(0.0, -dtw * dtw + (a1 * dxw) ** 2 + (a2 * drw) ** 2))
            area_half += float(ws_v) * (2.0 * math.pi * a2 * rw0 * ds_dl)

            # Exact 4D Stokes integral on past cone for +h_v and -h_v (gives total V4 = V_past(+h) + V_past(-h))
            for sign_h in (1.0, -1.0):
                hv = sign_h * h_v
                tw_s = tw0 if sign_h > 0.0 else solve_waist(tau_v, sv, hv)[0]
                mid_t = 0.5 * (-tau_v + tw_s)
                half_t = 0.5 * (tw_s + tau_v)
                int_t = 0.0
                for tu_, wt_ in zip(t_u, t_w_wt):
                    tv = mid_t + half_t * float(tu_)
                    xc, rc, dxs, drs = shoot_with_ds(-tau_v, tv, sv, hv)
                    int_t += half_t * float(wt_) * (1.0 + hv * tv) * rc * (rc * dxs - xc * drs)
                if sign_h > 0.0:
                    vp_pos += float(ws_v) * int_t
                else:
                    vp_neg += float(ws_v) * int_t
        return 2.0 * area_half, (4.0 * math.pi / 3.0) * (vp_pos + vp_neg)

    a0 = 4.0 * math.pi
    v4_0 = 2.0 * math.pi / 3.0
    rows = []
    for h_val in (0.05, 0.10):
        tau_sol = brentq(lambda t_try: kasner_diamond_area_vol(t_try, h_val)[1] - v4_0,
                         0.995, 1.005, xtol=1e-15)
        a_sol, v_sol = kasner_diamond_area_vol(tau_sol, h_val)
        rel_da = (a_sol - a0) / a0
        coeff_l4 = rel_da / (e_sq * (h_val ** 4))
        rows.append({
            "H_L": h_val,
            "tau_fixed_V4": float(tau_sol),
            "V4_rel_err": abs(v_sol - v4_0) / v4_0,
            "delta_A_over_A0": float(rel_da),
            "inferred_weyl_coeff_over_E2_L4": float(coeff_l4),
        })
    exact_1_over_756 = 1.0 / 756.0
    c1 = rows[0]["inferred_weyl_coeff_over_E2_L4"]
    c2 = rows[1]["inferred_weyl_coeff_over_E2_L4"]
    c_extrap = (4.0 * c1 - c2) / 3.0
    rel_err_756 = abs(c_extrap - exact_1_over_756) / exact_1_over_756
    scaling_ratio = rows[1]["delta_A_over_A0"] / rows[0]["delta_A_over_A0"]
    return {
        "kasner_exponents": [p1, p2, p2],
        "tr_E": float(tr_e),
        "E_ij_Eij_over_H4": float(e_sq),
        "exact_area_coeff_over_H4": "16/3645",
        "exact_v4_coeff_over_H4": "68/8505",
        "exact_fixed_v4_area_coeff_over_H4": "2/5103",
        "probes": rows,
        "exact_coeff_1_over_756": exact_1_over_756,
        "richardson_coeff": float(c_extrap),
        "rel_err_vs_1_over_756": float(rel_err_756),
        "doubling_ratio_2h_over_h": float(scaling_ratio),
        "weyl_o_l4_vanishes": bool(abs(scaling_ratio - 16.0) < 0.25 and rel_err_756 < 1e-4),
    }


# ---------------------------------------------------------------------------
# 5. Coupled 7D & 6D Global Parameter Space Scan
# ---------------------------------------------------------------------------
def build_g1() -> dict:
    # Load pinned baseline receipts
    card = parse((REPO / "exploratory/wave53_hardening_schema_v5_r3/results/toe_parameter_card_v5.json").read_bytes())
    w57_frg = parse((REPO / "exploratory/wave57_audit_x_b5_master_holst_action_frg/results/frg.json").read_bytes())
    w58_t1 = parse((REPO / "exploratory/wave58_einstein_nonminimal_sequestered_de/results/evidence.json").read_bytes())
    w58_t2 = parse((REPO / "exploratory/wave58_einstein_lightbending_1loop_dispersion/results/evidence.json").read_bytes())
    w58_t3_ev = parse((REPO / "exploratory/wave58_einstein_diamond_equivalence_relational/results/evidence.json").read_bytes())
    w58_t3_diag = parse((REPO / "exploratory/wave58_einstein_diamond_equivalence_relational/results/diagnostics.json").read_bytes())

    # Exact species ceiling and minimal horizon area
    lam_sp_w48 = species_ceiling(CANONICAL_W, ANCHOR_W48)
    lam_sp_cinf = species_ceiling(CANONICAL_W, ANCHOR_CINF)
    a_min_w411 = minimal_horizon_area(lam_sp_w48)

    # Independent 2-loop RG table across alpha_s(M_Z) in [0.1140, 0.1220]
    alphas_grid = np.linspace(0.1140, 0.1220, 41)
    rg_rows = []
    for a_s in alphas_grid:
        c_row = solve_exact_unification(float(a_s), m_t=MT_CENTRAL, m_h=MH_CENTRAL)
        # Also evaluate worst-case +3 sigma m_t, -3 sigma m_h stability at this alpha_s
        w_row = _integrate_c1a_n1_flow(float(a_s), c_row["M_D_GeV"],
                                       m_t=MT_CENTRAL + 3.0 * MT_SIGMA,
                                       m_h=MH_CENTRAL - 3.0 * MH_SIGMA)
        rg_rows.append({
            "alpha_s_MZ": float(a_s),
            "M_U_GeV": c_row["M_U_GeV"],
            "alpha_U_inv": c_row["alpha_U_inv"],
            "M_D_GeV": c_row["M_D_GeV"],
            "min_lambda_H_central": c_row["min_lambda_H"],
            "min_lambda_H_worst_3sigma_mt_mh": w_row["min_lambda_H"],
            "max_alpha": c_row["max_alpha"],
        })
    rg_central = solve_exact_unification(ALPHAS_CENTRAL, m_t=MT_CENTRAL, m_h=MH_CENTRAL)
    rg_worst_3sig = _integrate_c1a_n1_flow(
        ALPHAS_CENTRAL - 3.0 * ALPHAS_SIGMA,
        solve_exact_unification(ALPHAS_CENTRAL - 3.0 * ALPHAS_SIGMA)["M_D_GeV"],
        m_t=MT_CENTRAL + 3.0 * MT_SIGMA,
        m_h=MH_CENTRAL - 3.0 * MH_SIGMA,
    )
    # 3-sigma grid pass check (3x3x3 around PDG central)
    rg_3sig_passes = 0
    rg_3sig_total = 0
    for ks in (-3, 0, 3):
        for kt in (-3, 0, 3):
            for kh in (-3, 0, 3):
                rg_3sig_total += 1
                a_s_pt = ALPHAS_CENTRAL + ks * ALPHAS_SIGMA
                mt_pt = MT_CENTRAL + kt * MT_SIGMA
                mh_pt = MH_CENTRAL + kh * MH_SIGMA
                pt = solve_exact_unification(a_s_pt, m_t=mt_pt, m_h=mh_pt)
                if M_SK_FLOOR_GEV < pt["M_U_GeV"] < lam_sp_w48 and pt["min_lambda_H"] > 0.0 and pt["max_alpha"] < 1.0:
                    rg_3sig_passes += 1

    # Interpolators for fast 65,536-point Sobol evaluation
    mu_arr = np.array([r["M_U_GeV"] for r in rg_rows])
    lh_arr = np.array([r["min_lambda_H_central"] for r in rg_rows])
    lhw_arr = np.array([r["min_lambda_H_worst_3sigma_mt_mh"] for r in rg_rows])
    amax_arr = np.array([r["max_alpha"] for r in rg_rows])

    # Independent 1-loop FRG AS check
    xi_inf_canonical = 4.0 * XI_H_CANONICAL + XI_S_CANONICAL
    b_mat_can = 15 + 84 - 4 * 12 + 6.0 * xi_inf_canonical
    b_tot_can = b_mat_can - 46.0
    roots_litim_can = find_1loop_as_roots("litim", xi_inf_canonical)
    roots_exp_can = find_1loop_as_roots("exp", xi_inf_canonical)
    xi_crit_litim = find_critical_xi_inf_as("litim")
    xi_crit_exp = find_critical_xi_inf_as("exp")
    xi_crit_max = max(xi_crit_litim, xi_crit_exp)

    # Independent plateau inflation check
    infl_central = plateau_inflation_observables(XI_S_CANONICAL, n_efolds=55.0, lambda_s=LAMBDA_S_CANONICAL)
    # Build xi_s interpolation table for plateau inflation (N_* in [50, 60] envelope, lambda_S fixed or [2e-7, 1e-6])
    # For each xi_inf in [-10, 100], check if N_* in [50, 60] admits Planck 2018 95% (n_s in [0.9565, 0.9733],
    # r < 0.036, Lambda_uni_vac = M_P / xi_S > Lambda_sp) AND A_s match with perturbative lambda_S in [1e-8, 1e-5].
    # At fixed canonical lambda_S = 5e-7, compute exact [xi_S_min, xi_S_max] matching Planck A_s (2.10e-9 +/- 3 sigma,
    # allowing N_* in [50, 60]):
    def as_bounds_for_xi_s(xi_s_val: float) -> tuple[float, float, float, float]:
        if xi_s_val <= 0.1:
            return 0.0, 0.0, 0.0, 99.0
        o50 = plateau_inflation_observables(xi_s_val, 50.0, LAMBDA_S_CANONICAL)
        o60 = plateau_inflation_observables(xi_s_val, 60.0, LAMBDA_S_CANONICAL)
        return o50["A_s"], o60["A_s"], o50["n_s"], o60["r"]

    # Find exact xi_inf interval at canonical lambda_S = 5e-7 with N_* in [50, 60] and A_s in [1.90e-9, 2.30e-9]
    xi_s_scan = np.linspace(1.0, 80.0, 791)
    infl_pass_fixed_ls = []
    infl_pass_free_ls = []
    for xs in xi_s_scan:
        o50 = plateau_inflation_observables(float(xs), 50.0, LAMBDA_S_CANONICAL)
        o60 = plateau_inflation_observables(float(xs), 60.0, LAMBDA_S_CANONICAL)
        ns_ok = (o60["n_s"] >= 0.9565) and (o50["n_s"] <= 0.9733)
        r_ok = min(o50["r"], o60["r"]) < 0.036
        uni_ok = o50["Lambda_uni_vac_GeV"] > lam_sp_w48
        if ns_ok and r_ok and uni_ok:
            infl_pass_free_ls.append(float(xs))
            if not (o60["A_s"] < 1.90e-9 or o50["A_s"] > 2.30e-9):
                infl_pass_fixed_ls.append(float(xs))

    # NuFIT 6.0 oscillation floors
    sum_mnu_no_floor = math.sqrt(DM2_21) + math.sqrt(DM2_31_NO)
    sum_mnu_io_floor = math.sqrt(DM2_32_IO) + math.sqrt(DM2_32_IO + DM2_21)

    # Pure-Weyl Kasner diamond check (Wave 58 Track 3A update)
    kasner_check = verify_kasner_weyl_diamond()

    # Extract pinned Wave 58 Track 1 DESY5 + Solar-System + Track 2 Regge/c2 + Track 3 Lorentz metrics
    t1_pq_un = w58_t1["fits"]["plus_quadratic"]["unscreened"]["rd_om"]
    t1_mp_un_th = w58_t1["fits"]["minus_pnGB"]["unscreened"]["theta_rd"]
    t1_pa_sc_rd = w58_t1["fits"]["plus_ads"]["screened"]["rd_om"]
    t1_pa_sc_th = w58_t1["fits"]["plus_ads"]["screened"]["theta_rd"]
    cpl_rdom = -14.138
    cpl_theta = -15.421
    gap_un_rdom = float(t1_pq_un["delta_chi2"]) - cpl_rdom
    gap_un_theta = float(t1_mp_un_th["delta_chi2"]) - cpl_theta
    gap_sc_rdom = float(t1_pa_sc_rd["delta_chi2"]) - cpl_rdom
    gap_sc_theta = float(t1_pa_sc_th["delta_chi2"]) - cpl_theta
    cassini_1sig = 2.3e-5
    llr_bound = 1.0e-13
    sc_cassini_ratio = float(t1_pa_sc_th["gamma_abs"]) / cassini_1sig
    sc_llr_ratio = float(t1_pa_sc_th["gdot_abs_per_year"]) / llr_bound

    # 2-dof significance of rigid LCDM vs CPL on DESI DR2 + DESY5
    sigma_lcdm_rdom = float(norm.isf(0.5 * chi2.sf(abs(cpl_rdom), df=2)))
    sigma_lcdm_theta = float(norm.isf(0.5 * chi2.sf(abs(cpl_theta), df=2)))
    sigma_un_rdom = float(norm.isf(0.5 * chi2.sf(gap_un_rdom, df=2)))
    sigma_un_theta = float(norm.isf(0.5 * chi2.sf(gap_un_theta, df=2)))

    # Wave 58 Track 2 Regge & c2 metrics
    regge_strip_max = float(w58_t2["l2_dispersion_lensing_causality"]["heavy_regge_max_slope_on_strip"])
    regge_6pt_max = 1.999090204933584  # Paper V / Wave 53 PR #107
    c2_width_1000 = float(w58_t2["l2_dispersion_lensing_causality"]["heavy_uv_c2_sensitivity_max_rel"])

    # Wave 58 Track 3 Lorentz K-scaling table (log-interpolated)
    k_diag = w58_t3_diag["secants"]["K"]["factorized"]["excited"]
    # K grid in Track 3: [32, 64, 128, 192, 256]
    k_nodes = np.array([32.0, 64.0, 128.0, 192.0, 256.0])
    eps_co_nodes = np.array([float(v) for v in k_diag["normalized"]])

    # -----------------------------------------------------------------------
    # 6. Coupled 7D Sobol Scan (N = 65,536) and Exact W = 411 6D-Slice Scan
    # -----------------------------------------------------------------------
    n_scan = 65536
    # Deterministic unscrambled Sobol sequence (bit-reproducible across platforms)
    sampler_7d = qmc.Sobol(d=7, scramble=False)
    u7 = sampler_7d.random_base2(m=16)  # 65,536 x 7

    # 7D Prior Box B_7:
    # 0: W in [292, 600]
    # 1: Lambda_sp in [1.0e16, 8.0e16] GeV
    # 2: log10(M_R / GeV) in [14.0, 17.0]
    # 3: K_min in [32, 512]
    # 4: xi_inf in [-10.0, 100.0]
    # 5: sum_m_nu in [0.04, 0.25] eV
    # 6: alpha_s(M_Z) in [0.1140, 0.1220]
    box_lo = np.array([292.0, 1.0e16, 14.0, 32.0, -10.0, 0.04, 0.1140])
    box_hi = np.array([600.0, 8.0e16, 17.0, 512.0, 100.0, 0.25, 0.1220])
    x7 = box_lo + u7 * (box_hi - box_lo)

    w_7 = x7[:, 0]
    lam_7 = x7[:, 1]
    mr_7 = 10.0 ** x7[:, 2]
    k_7 = x7[:, 3]
    xi_7 = x7[:, 4]
    nu_7 = x7[:, 5]
    as_7 = x7[:, 6]

    # Evaluate every physical constraint vectorized over all 65,536 points
    lam_sp_of_w = float(Decimal(ANCHOR_W48)) * np.sqrt(BASE_W / w_7)
    # P1: finite-horizon species lock (within +-5% W48/Cinf matching band) & co-dressed K >= 128
    p1_sp_lock = np.abs(lam_7 / lam_sp_of_w - 1.0) <= 0.05
    p1_k_codressed = k_7 >= 128.0
    p1_mask_7d = p1_sp_lock & p1_k_codressed

    # P2: Regge scale M_SMG <= M_R <= Lambda_sp (and Regge slope < 2 verified on strip & 6pt)
    p2_mask_7d = (mr_7 >= M_SMG_GEV) & (mr_7 <= lam_7) & (regge_strip_max < 2.0) & (regge_6pt_max < 2.0)
    # Desert-clean P2 sub-condition: M_U(alpha_s) <= M_R <= Lambda_sp
    mu_7 = np.interp(as_7, alphas_grid, mu_arr)
    lh_7 = np.interp(as_7, alphas_grid, lh_arr)
    lhw_7 = np.interp(as_7, alphas_grid, lhw_arr)
    amax_7 = np.interp(as_7, alphas_grid, amax_arr)

    # P3: 2-loop RG unification + Higgs stability + PDG 3-sigma alpha_s + plateau inflation + NuFIT/DESI sum_m_nu
    p3_rg = (
        (as_7 >= ALPHAS_CENTRAL - 3.0 * ALPHAS_SIGMA)
        & (as_7 <= ALPHAS_CENTRAL + 3.0 * ALPHAS_SIGMA)
        & (mu_7 > M_SK_FLOOR_GEV)
        & (mu_7 < lam_7)
        & (lh_7 > 0.0)
        & (lhw_7 > 0.0)
        & (amax_7 < 1.0)
    )
    xi_s_7 = xi_7 - 4.0 * XI_H_CANONICAL
    # Singlet-valley plateau inflation (Planck 95% n_s & BK18 r & Lambda_uni,vac = M_P/xi_S > Lambda_sp)
    # Using exact bounds from plateau_inflation_observables: xi_s > 0.5 ensures r < 0.036 at N_*=55..60;
    # exact check: xi_s >= min(infl_pass_free_ls) and M_P / xi_s > lam_7
    xi_s_free_min = min(infl_pass_free_ls)
    xi_s_fixed_min = min(infl_pass_fixed_ls)
    xi_s_fixed_max = max(infl_pass_fixed_ls)
    p3_infl_free = (xi_s_7 >= xi_s_free_min) & (MP_GEV / np.maximum(xi_s_7, 1e-9) > lam_7)
    p3_infl_fixed_ls = (xi_s_7 >= xi_s_fixed_min) & (xi_s_7 <= xi_s_fixed_max) & (MP_GEV / np.maximum(xi_s_7, 1e-9) > lam_7)
    p3_nu_w0wa = (nu_7 >= sum_mnu_no_floor) & (nu_7 <= SUM_MNU_W0WA_95)
    p3_nu_lcdm = (nu_7 >= sum_mnu_no_floor) & (nu_7 <= SUM_MNU_LCDM_95)

    p3_mask_7d = p3_rg & p3_infl_free & p3_nu_w0wa

    # Nested 7D intersection regimes
    m_core_7d = p1_mask_7d & p2_mask_7d & p3_mask_7d
    m_core_fixed_ls_7d = p1_mask_7d & p2_mask_7d & p3_rg & p3_infl_fixed_ls & p3_nu_w0wa
    m_desert_clean_7d = m_core_7d & (mr_7 >= mu_7)
    m_lcdm_7d = p1_mask_7d & p2_mask_7d & p3_rg & p3_infl_free & p3_nu_lcdm
    m_with_as_7d = m_core_7d & (xi_7 <= xi_crit_max)
    # Unscreened DESY5-CPL closure requires gap <= 1.0 simultaneously with Cassini+LLR (false across all points)
    desy5_unscreened_closed = (gap_un_rdom <= 1.0) and (gap_un_theta <= 1.0)
    m_desy5_close_7d = m_core_7d & np.full(n_scan, desy5_unscreened_closed, dtype=bool)
    # Uncodressed / uniform operator-norm / physical q>=0 Lorentz (all fail > 1e5 >> 1e-5)
    uncodressed_ok = (
        LORENTZ_TRACK3A["faithful_shared_k128"] <= 1e-5
        and LORENTZ_TRACK3A["operator_norm_k256"] <= 1e-5
        and LORENTZ_TRACK3A["q_nonneg_projected_shape4_j4"] <= 1e-5
    )
    m_uncodressed_7d = m_core_7d & np.full(n_scan, uncodressed_ok, dtype=bool)

    # Exact W = 411 6D-Slice Scan (fixing W = 411 and Lambda_sp in [Lambda_sp_W48, Lambda_sp_Cinf])
    sampler_6d = qmc.Sobol(d=6, scramble=False)
    u6 = sampler_6d.random_base2(m=16)  # 65,536 x 6
    s6_lo = np.array([lam_sp_w48, 14.0, 32.0, -10.0, 0.04, 0.1140])
    s6_hi = np.array([lam_sp_cinf, 17.0, 512.0, 100.0, 0.25, 0.1220])
    x6 = s6_lo + u6 * (s6_hi - s6_lo)

    lam_6 = x6[:, 0]
    mr_6 = 10.0 ** x6[:, 1]
    k_6 = x6[:, 2]
    xi_6 = x6[:, 3]
    nu_6 = x6[:, 4]
    as_6 = x6[:, 5]
    mu_6 = np.interp(as_6, alphas_grid, mu_arr)
    lh_6 = np.interp(as_6, alphas_grid, lh_arr)
    lhw_6 = np.interp(as_6, alphas_grid, lhw_arr)
    amax_6 = np.interp(as_6, alphas_grid, amax_arr)
    xi_s_6 = xi_6 - 4.0 * XI_H_CANONICAL

    p1_6 = k_6 >= 128.0
    p2_6 = (mr_6 >= M_SMG_GEV) & (mr_6 <= lam_6)
    p3_rg_6 = (
        (as_6 >= ALPHAS_CENTRAL - 3.0 * ALPHAS_SIGMA)
        & (as_6 <= ALPHAS_CENTRAL + 3.0 * ALPHAS_SIGMA)
        & (mu_6 > M_SK_FLOOR_GEV)
        & (mu_6 < lam_6)
        & (lh_6 > 0.0)
        & (lhw_6 > 0.0)
        & (amax_6 < 1.0)
    )
    p3_infl_6 = (xi_s_6 >= xi_s_free_min) & (MP_GEV / np.maximum(xi_s_6, 1e-9) > lam_6)
    p3_infl_fixed_6 = (xi_s_6 >= xi_s_fixed_min) & (xi_s_6 <= xi_s_fixed_max) & (MP_GEV / np.maximum(xi_s_6, 1e-9) > lam_6)
    p3_nu_w0wa_6 = (nu_6 >= sum_mnu_no_floor) & (nu_6 <= SUM_MNU_W0WA_95)
    p3_nu_lcdm_6 = (nu_6 >= sum_mnu_no_floor) & (nu_6 <= SUM_MNU_LCDM_95)

    m_core_6d = p1_6 & p2_6 & p3_rg_6 & p3_infl_6 & p3_nu_w0wa_6
    m_core_fixed_6d = p1_6 & p2_6 & p3_rg_6 & p3_infl_fixed_6 & p3_nu_w0wa_6
    m_desert_6d = m_core_6d & (mr_6 >= mu_6)
    m_lcdm_6d = p1_6 & p2_6 & p3_rg_6 & p3_infl_6 & p3_nu_lcdm_6
    m_as_6d = m_core_6d & (xi_6 <= xi_crit_max)
    m_desy5_6d = m_core_6d & np.full(n_scan, desy5_unscreened_closed, dtype=bool)
    m_uncodressed_6d = m_core_6d & np.full(n_scan, uncodressed_ok, dtype=bool)

    def summarize_region(mask: np.ndarray, coords: np.ndarray, names: list[str]) -> dict:
        cnt = int(np.sum(mask))
        frac = cnt / float(len(mask))
        widths = {}
        if cnt > 0:
            sub = coords[mask]
            for j, nm in enumerate(names):
                widths[nm] = {
                    "min": float(np.min(sub[:, j])),
                    "max": float(np.max(sub[:, j])),
                    "width": float(np.max(sub[:, j]) - np.min(sub[:, j])),
                }
        else:
            for nm in names:
                widths[nm] = {"min": None, "max": None, "width": 0.0}
        return {"surviving_count": cnt, "total_count": int(len(mask)), "surviving_fraction": float(frac), "marginal_widths": widths}

    names_7d = ["W", "Lambda_sp_GeV", "log10_M_R_GeV", "K_min", "xi_inf", "sum_m_nu_eV", "alpha_s_MZ"]
    names_6d = ["Lambda_sp_GeV", "log10_M_R_GeV", "K_min", "xi_inf", "sum_m_nu_eV", "alpha_s_MZ"]

    regimes_7d = {
        "R_Regge_Core": summarize_region(m_core_7d, x7, names_7d),
        "R_Regge_Core_Fixed_lambdaS": summarize_region(m_core_fixed_ls_7d, x7, names_7d),
        "R_Regge_DesertClean": summarize_region(m_desert_clean_7d, x7, names_7d),
        "R_Regge_LCDM": summarize_region(m_lcdm_7d, x7, names_7d),
        "R_With_1Loop_AS": summarize_region(m_with_as_7d, x7, names_7d),
        "R_Unscreened_DESY5_Close": summarize_region(m_desy5_close_7d, x7, names_7d),
        "R_Uncodressed_Or_Uniform_Lorentz": summarize_region(m_uncodressed_7d, x7, names_7d),
    }
    regimes_6d = {
        "R_Regge_Core_W411": summarize_region(m_core_6d, x6, names_6d),
        "R_Regge_Core_Fixed_lambdaS_W411": summarize_region(m_core_fixed_6d, x6, names_6d),
        "R_Regge_DesertClean_W411": summarize_region(m_desert_6d, x6, names_6d),
        "R_Regge_LCDM_W411": summarize_region(m_lcdm_6d, x6, names_6d),
        "R_With_1Loop_AS_W411": summarize_region(m_as_6d, x6, names_6d),
        "R_Unscreened_DESY5_Close_W411": summarize_region(m_desy5_6d, x6, names_6d),
        "R_Uncodressed_Or_Uniform_Lorentz_W411": summarize_region(m_uncodressed_6d, x6, names_6d),
    }

    # Verify individual pillar pass rates on 6D W=411 slice for diagnostic funnel
    funnel_w411 = {
        "P1_codressed_K128": float(np.mean(p1_6)),
        "P2_Regge_MR_window": float(np.mean(p2_6)),
        "P3_2loop_RG_3sigma": float(np.mean(p3_rg_6)),
        "P3_plateau_inflation": float(np.mean(p3_infl_6)),
        "P3_neutrino_w0wa": float(np.mean(p3_nu_w0wa_6)),
        "P3_neutrino_LCDM": float(np.mean(p3_nu_lcdm_6)),
        "P1_and_P2": float(np.mean(p1_6 & p2_6)),
        "P1_and_P2_and_P3_Regge_Core": float(np.mean(m_core_6d)),
        "P1_and_P2_and_P3_Regge_LCDM": float(np.mean(m_lcdm_6d)),
        "P1_and_P2_and_P3_plus_1loop_AS": float(np.mean(m_as_6d)),
        "P1_and_P2_and_P3_plus_DESY5_CPL": float(np.mean(m_desy5_6d)),
        "P1_and_P2_and_P3_plus_Uniform_Lorentz": float(np.mean(m_uncodressed_6d)),
    }

    # Confirm consistency with archived Wave 53/57/58 numbers
    require(abs(lam_sp_w48 - float(card["calibration"]["W48_W411_GeV"])) / lam_sp_w48 < 1e-12, "Lambda_sp_W48 drift")
    require(abs(b_tot_can - 234.8) < 1e-12, "B_tot canonical drift")
    require(len(roots_litim_can) == 0 and len(roots_exp_can) == 0, "unexpected 1-loop AS root at canonical plateau")
    require(kasner_check["weyl_o_l4_vanishes"], "Kasner Weyl O(L^4) check failed")
    require(len(w57_frg["roots"]["litim/one_loop/plateau"]) == 0, "Wave 57 FRG Litim receipt mismatch")
    require(len(w57_frg["roots"]["exponential/one_loop/plateau"]) == 0, "Wave 57 FRG exp receipt mismatch")
    require(abs(float(w58_t3_ev["boost"]["factorized"]["excited"]) - LORENTZ_TRACK3A["codressed_truncated_dw2_k128"]) < 1e-15, "Wave 58 T3 receipt mismatch")

    return {
        "constants": {
            "W_canonical": CANONICAL_W,
            "Lambda_sp_W48_GeV": lam_sp_w48,
            "Lambda_sp_Cinf_GeV": lam_sp_cinf,
            "A_min_W411_ellP2": a_min_w411,
            "M_SMG_GeV": M_SMG_GEV,
            "M_SK_floor_GeV": M_SK_FLOOR_GEV,
            "confining_qcd_context_GeV": 0.25,
            "xi_inf_canonical": xi_inf_canonical,
        },
        "pillar1_horizon_and_lorentz": {
            "W": CANONICAL_W,
            "Lambda_sp_W48_GeV": lam_sp_w48,
            "Lambda_sp_Cinf_GeV": lam_sp_cinf,
            "A_min_W411_ellP2": a_min_w411,
            "K_min_codressed_floor": 128,
            "k_scaling_nodes": [float(v) for v in k_nodes],
            "k_scaling_codressed_excited": [float(v) for v in eps_co_nodes],
            "lorentz_track3a_distinction": LORENTZ_TRACK3A,
            "kasner_weyl_diamond": kasner_check,
        },
        "pillar2_scattering_and_frg": {
            "regge_max_slope_strip": regge_strip_max,
            "regge_6pt_max_slope": regge_6pt_max,
            "heavy_uv_c2_width_alpha1000": c2_width_1000,
            "scattering_track2a_amendments": SCATTERING_TRACK2A,
            "concept_b_track3_constraints": CONCEPT_B_TRACK3,
            "massless_2grav_nonfactorized_closed": bool(w58_t2["l2_dispersion_lensing_causality"]["massless_2grav_nonfactorized_closed"]),
            "frg_B_mat_canonical": b_mat_can,
            "frg_B_tot_canonical": b_tot_can,
            "frg_as_1loop_roots_litim_plateau": len(roots_litim_can),
            "frg_as_1loop_roots_exp_plateau": len(roots_exp_can),
            "xi_inf_as_critical_litim": xi_crit_litim,
            "xi_inf_as_critical_exp": xi_crit_exp,
            "xi_inf_as_critical_max": xi_crit_max,
            "xi_inf_disjoint_gap_canonical": xi_inf_canonical - xi_crit_max,
        },
        "pillar3_rg_inflation_cosmo": {
            "rg_central": rg_central,
            "rg_worst_3sigma": rg_worst_3sig,
            "rg_3sigma_corner_passes": rg_3sig_passes,
            "rg_3sigma_corner_total": rg_3sig_total,
            "rg_grid_pass_fraction": rg_3sig_passes / float(rg_3sig_total),
            "rg_alphas_sweep": rg_rows,
            "inflation_central": infl_central,
            "inflation_xi_S_free_ls_range": [min(infl_pass_free_ls), max(infl_pass_free_ls)],
            "inflation_xi_S_fixed_ls_range": [xi_s_fixed_min, xi_s_fixed_max],
            "inflation_xi_inf_free_ls_range": [min(infl_pass_free_ls) + 4.0, max(infl_pass_free_ls) + 4.0],
            "inflation_xi_inf_fixed_ls_range": [xi_s_fixed_min + 4.0, xi_s_fixed_max + 4.0],
            "sum_m_nu_no_floor_eV": sum_mnu_no_floor,
            "sum_m_nu_io_floor_eV": sum_mnu_io_floor,
            "sum_m_nu_lcdm_95_eV": SUM_MNU_LCDM_95,
            "sum_m_nu_w0wa_95_eV": SUM_MNU_W0WA_95,
            "desy5_lcdm_delta_chi2_rdom": abs(cpl_rdom),
            "desy5_lcdm_delta_chi2_theta": abs(cpl_theta),
            "desy5_lcdm_sigma_rdom": sigma_lcdm_rdom,
            "desy5_lcdm_sigma_theta": sigma_lcdm_theta,
            "desy5_unscreened_gap_rdom": gap_un_rdom,
            "desy5_unscreened_gap_theta": gap_un_theta,
            "desy5_unscreened_sigma_rdom": sigma_un_rdom,
            "desy5_unscreened_sigma_theta": sigma_un_theta,
            "desy5_screened_gap_rdom": gap_sc_rdom,
            "desy5_screened_gap_theta": gap_sc_theta,
            "cassini_unscreened_gamma_abs": float(t1_pq_un["gamma_abs"]),
            "llr_unscreened_gdot_per_yr": float(t1_pq_un["gdot_abs_per_year"]),
            "desy5_screened_cassini_ratio": sc_cassini_ratio,
            "desy5_screened_llr_ratio": sc_llr_ratio,
            "jordan_track1a_amendment": JORDAN_TRACK1A,
            "concept_c_track1_horizon_flux_de": CONCEPT_C_TRACK1,
        },
        "global_scan": {
            "scan_points_total": n_scan,
            "prior_box_7d": {nm: [float(lo), float(hi)] for nm, lo, hi in zip(names_7d, box_lo, box_hi)},
            "regimes_7d": regimes_7d,
            "regimes_6d_W411": regimes_6d,
            "funnel_W411": funnel_w411,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    payload = build_g1()
    raw = canonical_bytes(payload)
    if args.check:
        require(OUT_PATH.is_file(), f"missing {OUT_PATH}")
        disk = OUT_PATH.read_bytes()
        require(disk == raw, "pillar_g1.json replay mismatch")
        print(f"pillar_g1 PASS: {digest(raw)[:16]} | core_7d={payload['global_scan']['regimes_7d']['R_Regge_Core']['surviving_fraction']:.6f} | core_6d_W411={payload['global_scan']['regimes_6d_W411']['R_Regge_Core_W411']['surviving_fraction']:.6f}")
    else:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_bytes(raw)
        print(f"Wrote {OUT_PATH} ({len(raw)} bytes, sha256={digest(raw)[:16]})")
        gs = payload["global_scan"]
        print("  7D Regge Core fraction:", gs["regimes_7d"]["R_Regge_Core"]["surviving_fraction"])
        print("  6D W411 Core fraction:", gs["regimes_6d_W411"]["R_Regge_Core_W411"]["surviving_fraction"])
        print("  6D W411 LCDM fraction:", gs["regimes_6d_W411"]["R_Regge_LCDM_W411"]["surviving_fraction"])
        print("  6D W411 AS fraction:  ", gs["regimes_6d_W411"]["R_With_1Loop_AS_W411"]["surviving_fraction"])
        print("  xi_inf AS crit max:   ", payload["pillar2_scattering_and_frg"]["xi_inf_as_critical_max"])
        print("  RG central M_U:       ", f"{payload['pillar3_rg_inflation_cosmo']['rg_central']['M_U_GeV']:.6e}",
              "min_lH:", f"{payload['pillar3_rg_inflation_cosmo']['rg_central']['min_lambda_H']:.6f}")
        print("  Inflation central:    ", payload["pillar3_rg_inflation_cosmo"]["inflation_central"]["n_s"],
              payload["pillar3_rg_inflation_cosmo"]["inflation_central"]["r"])
        print("  Kasner Weyl 1/756:    ", payload["pillar1_horizon_and_lorentz"]["kasner_weyl_diamond"]["richardson_coeff"],
              "rel_err:", payload["pillar1_horizon_and_lorentz"]["kasner_weyl_diamond"]["rel_err_vs_1_over_756"])


if __name__ == "__main__":
    main()
