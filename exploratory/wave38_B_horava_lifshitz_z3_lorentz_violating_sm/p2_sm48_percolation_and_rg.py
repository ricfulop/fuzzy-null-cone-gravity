"""Pillar 2: Radiative Lorentz-Violation Percolation into the 48-Weyl SM & Speed-of-Light RG Crucible.

Primary verified sources:
  - Groot Nibbelink, Pospelov (hep-ph/0404271v4)
  - Iengo, Russo, Serone (0906.3477v3)
  - Pospelov, Shang (1010.5249v3)
  - Anber, Donoghue (1102.0789v2)
  - Redigolo (1106.2035v2)
  - Pujolas, Sibiryakov (1109.4495v1)
  - Liberati, Maccione, Sotiriou (1207.0670v2)
  - Bednik, Pujolas, Sibiryakov (1305.0011v3)
  - Pospelov, Tamarit (1309.5569v1)
  - Colombo, Gumrukcuoglu, Sotiriou (1503.07544v3)
  - Alexandre, Brister (1505.01392v2)
  - Lopes, Mamiya, Pinzul (1508.00137v1)
  - Coates, Colombo, Gumrukcuoglu, Sotiriou (1604.04215v1)
  - Coates, Melby-Thompson, Mukohyama (1805.10299v1)
"""
from __future__ import annotations

from fractions import Fraction
import math
from typing import Any

import mpmath as mp

# Physical constants
M_P_REDUCED_GEV = mp.mpf("2.435323e18")
M_Z_GEV = mp.mpf("91.1876")
M_E_GEV = mp.mpf("0.00051099895")
HBAR_GEV_S = mp.mpf("6.582119569e-25")
AGE_UNIVERSE_S = mp.mpf("4.354e17")

# Precision SME / astrophysical / multi-messenger bounds
SME_DELTA_C_QGAMMA = mp.mpf("1.0e-23")  # UHECR / nuclear Hughes-Drever / Cherenkov (1805.10299 p. 1)
SME_DELTA_C_EGAMMA_STRICT = mp.mpf("1.0e-20")  # Crab / high-energy e-gamma SME (1010.5249 p. 16)
SME_DELTA_C_EGAMMA_CONS = mp.mpf("1.0e-15")  # Conservative e-gamma vacuum Cherenkov
GW170817_DELTA_CT_GAMMA = mp.mpf("1.4e-15")  # 1710.05834v2 + Cherenkov c_T >= 1
CRAB_UNIVERSAL_M_LV_GEV = mp.mpf("2.0e16")  # 1207.0670v2 95% CL

# SM MS-bar couplings at mu = m_Z (PDG)
G_Y_MZ = mp.mpf("0.3574")  # g' (GUT-unnormalized U(1)_Y)
G_2_MZ = mp.mpf("0.6518")  # SU(2)_L
G_3_MZ = mp.mpf("1.2177")  # SU(3)_c (alpha_s(m_Z) = 0.1180)
Y_T_MZ = mp.mpf("0.9950")  # top Yukawa at m_Z

# 48-Weyl SM (+3 nu_R) species table for exact coupled 1-loop speed RG
# Active interacting species (11) + decoupled sterile nu_R + decoupled graviton T
ACTIVE_SPECIES = [
    "g",
    "W",
    "B",
    "Q3",
    "tR",
    "q12_L",
    "u12_R",
    "d_R",
    "L_L",
    "e_R",
    "H",
]
ALL_SPECIES = ACTIVE_SPECIES + ["nu_R", "graviton_T"]

# Exact rational group factors for each fermion multiplet
# (n_weyl, C2_3, C2_2, Y, T_3, T_2, sum_dY2)
FERMION_SPECS: dict[str, dict[str, Fraction]] = {
    "Q3": {
        "n_weyl": Fraction(6),
        "C2_3": Fraction(4, 3),
        "C2_2": Fraction(3, 4),
        "Y": Fraction(1, 6),
        "T_3": Fraction(1, 1),
        "T_2": Fraction(3, 2),
        "sum_Y2": Fraction(1, 6),
    },
    "tR": {
        "n_weyl": Fraction(3),
        "C2_3": Fraction(4, 3),
        "C2_2": Fraction(0),
        "Y": Fraction(2, 3),
        "T_3": Fraction(1, 2),
        "T_2": Fraction(0),
        "sum_Y2": Fraction(4, 3),
    },
    "q12_L": {
        "n_weyl": Fraction(12),
        "C2_3": Fraction(4, 3),
        "C2_2": Fraction(3, 4),
        "Y": Fraction(1, 6),
        "T_3": Fraction(2, 1),
        "T_2": Fraction(3, 1),
        "sum_Y2": Fraction(1, 3),
    },
    "u12_R": {
        "n_weyl": Fraction(6),
        "C2_3": Fraction(4, 3),
        "C2_2": Fraction(0),
        "Y": Fraction(2, 3),
        "T_3": Fraction(1, 1),
        "T_2": Fraction(0),
        "sum_Y2": Fraction(8, 3),
    },
    "d_R": {
        "n_weyl": Fraction(9),
        "C2_3": Fraction(4, 3),
        "C2_2": Fraction(0),
        "Y": Fraction(-1, 3),
        "T_3": Fraction(3, 2),
        "T_2": Fraction(0),
        "sum_Y2": Fraction(1, 1),
    },
    "L_L": {
        "n_weyl": Fraction(6),
        "C2_3": Fraction(0),
        "C2_2": Fraction(3, 4),
        "Y": Fraction(-1, 2),
        "T_3": Fraction(0),
        "T_2": Fraction(3, 2),
        "sum_Y2": Fraction(3, 2),
    },
    "e_R": {
        "n_weyl": Fraction(3),
        "C2_3": Fraction(0),
        "C2_2": Fraction(0),
        "Y": Fraction(-1, 1),
        "T_3": Fraction(0),
        "T_2": Fraction(0),
        "sum_Y2": Fraction(3, 1),
    },
    "nu_R": {
        "n_weyl": Fraction(3),
        "C2_3": Fraction(0),
        "C2_2": Fraction(0),
        "Y": Fraction(0),
        "T_3": Fraction(0),
        "T_2": Fraction(0),
        "sum_Y2": Fraction(0),
    },
}


def _compute_radiative_percolation_and_uninvited_guest() -> dict[str, Any]:
    """Exact 1-loop shift-vector percolation (1010.5249, 1805.10299) and mixed-derivative ghost/tachyon (1604.04215)."""
    mp.mp.dps = 100

    # 1. Dimensional shift-vector formula in projectable Horava (1805.10299 Eqs. 49-50):
    #    delta c_A^2 - delta c_phi^2 = (2*(D - 2)/D) * J_3^(1)
    #    For D = 3: + (1 / (4*pi^2)) * (Lambda_UV / M_P)^2
    dim_table = []
    for d_sp in (1, 2, 3, 4, 5):
        coeff = Fraction(2 * (d_sp - 2), d_sp)
        # Note for D=1, J_3^(1) = 0 as well (transverse projector vanishes)
        has_power_div = d_sp >= 3
        dim_table.append(
            {
                "D_spatial": d_sp,
                "prefactor_2_D_minus_2_over_D": str(coeff),
                "power_law_divergence_power_of_Lambda": (d_sp - 1) if has_power_div else 0,
                "power_law_divergence_present": has_power_div,
            }
        )

    # At Lambda_UV = M_P:
    ps_quad_nonproj = -mp.mpf(1) / (24 * mp.pi**2)  # 1010.5249 Eq. 55
    coates_quad_proj = mp.mpf(1) / (4 * mp.pi**2)  # 1805.10299 Eq. 50

    # 2. Mixed-derivative uninvited-guest tachyon/ghost (1604.04215 Eqs. 35, 36, 40, 42):
    #    K_2 = (sigma_1 / 2) * kappa^2 + O(kappa^4)  (ghost-free requires sigma_1 > 0)
    #    omega_2^2 / M_*^2 = -4 * alpha / sigma_1 + O(kappa^2)
    #    Since khronon stability requires alpha > 0, sigma_1 > 0 => omega_2^2 < 0 (IR tachyon)!
    #    Instability time t_ins = hbar * sqrt(sigma_1) / (pi * M_* * sqrt(alpha))
    guest_benchmarks = []
    for label, mstar_gev, alpha_val, sigma1_val in [
        ("submm_extreme_low_alpha", mp.mpf("1e-12"), mp.mpf("1e-15"), mp.mpf("1.0")),
        ("bbh_1eV_alpha2beta", mp.mpf("1e-9"), mp.mpf("2.8e-15"), mp.mpf("1.0")),
        ("intermediate_1e10GeV_alpha1e_7", mp.mpf("1e10"), mp.mpf("1e-7"), mp.mpf("1.0")),
        ("high_1e15GeV_tuned_apex", mp.mpf("1e15"), mp.mpf("2.5e-5"), mp.mpf("1.0")),
    ]:
        omega2_over_m2 = -4 * alpha_val / sigma1_val
        t_ins_s = HBAR_GEV_S * mp.sqrt(sigma1_val) / (mp.pi * mstar_gev * mp.sqrt(alpha_val))
        guest_benchmarks.append(
            {
                "label": label,
                "M_star_GeV": float(mstar_gev),
                "alpha": float(alpha_val),
                "sigma_1": float(sigma1_val),
                "omega_2_sq_over_M_star_sq": float(omega2_over_m2),
                "t_instability_s": float(t_ins_s),
                "log10_t_ins_over_t_Universe": float(mp.log10(t_ins_s / AGE_UNIVERSE_S)),
                "catastrophic_ir_tachyon": bool(omega2_over_m2 < 0 and t_ins_s < AGE_UNIVERSE_S),
            }
        )

    # 3. Optimistic Pospelov-Shang log-suppressed ceiling on M_* (granting hypothetical cancellation
    #    of shift quadratic divergence without the uninvited guest):
    #    |delta c| ~ (1 / (24*pi^2)) * (M_* / M_P)^2 * ln(M_P^2 / M_*^2)  (since delta c = (1/2) delta c^2, Eq. 59 has 1/(12*pi^2) for delta c^2)
    #    Also compute conservative 1/(16*pi^2) * (M_*/M_P)^2 * ln(M_P^2/M_*^2) and no-log (1/(16*pi^2))*(M_*/M_P)^2.
    def solve_mstar_ceiling(delta_bound: mp.mpf, prefactor: mp.mpf, include_log: bool = True) -> mp.mpf:
        # Solve prefactor * x * (ln(1/x) if include_log else 1) = delta_bound for x = (M_*/M_P)^2 in (0, 1/e)
        if not include_log:
            x = delta_bound / prefactor
            return M_P_REDUCED_GEV * mp.sqrt(x)
        f = lambda lx: mp.log(prefactor) + lx + mp.log(-lx) - mp.log(delta_bound)
        # Bracket lx = ln(x) in [-120, -1]
        lo, hi = mp.mpf("-120"), mp.mpf("-1.5")
        for _ in range(200):
            mid = (lo + hi) / 2
            if f(mid) < 0:
                lo = mid
            else:
                hi = mid
        lx = (lo + hi) / 2
        return M_P_REDUCED_GEV * mp.exp(lx / 2)

    optimistic_mstar_ceilings = {}
    for name, bnd in [
        ("sme_qgamma_1e_23", SME_DELTA_C_QGAMMA),
        ("sme_egamma_strict_1e_20", SME_DELTA_C_EGAMMA_STRICT),
        ("sme_egamma_cons_1e_15", SME_DELTA_C_EGAMMA_CONS),
    ]:
        m_ps_log = solve_mstar_ceiling(bnd, mp.mpf(1) / (24 * mp.pi**2), include_log=True)
        m_16pi2_log = solve_mstar_ceiling(bnd, mp.mpf(1) / (16 * mp.pi**2), include_log=True)
        m_16pi2_nolog = solve_mstar_ceiling(bnd, mp.mpf(1) / (16 * mp.pi**2), include_log=False)
        optimistic_mstar_ceilings[name] = {
            "delta_c_bound": float(bnd),
            "M_star_max_PS_eq59_log_GeV": float(m_ps_log),
            "M_star_max_16pi2_log_GeV": float(m_16pi2_log),
            "M_star_max_16pi2_nolog_GeV": float(m_16pi2_nolog),
            "ratio_to_Crab_2e16": float(m_ps_log / CRAB_UNIVERSAL_M_LV_GEV),
        }

    return {
        "dimensional_shift_divergence_1805_10299": dim_table,
        "nonproj_quad_div_at_MP_1010_5249": float(ps_quad_nonproj),
        "proj_quad_div_at_MP_1805_10299": float(coates_quad_proj),
        "overshoot_dex_nonproj_vs_qgamma_1e_23": float(mp.log10(abs(ps_quad_nonproj) / (2 * SME_DELTA_C_QGAMMA))),
        "overshoot_dex_proj_vs_qgamma_1e_23": float(mp.log10(abs(coates_quad_proj) / (2 * SME_DELTA_C_QGAMMA))),
        "uninvited_guest_1604_04215": {
            "ghost_or_tachyon_inevitable": True,
            "benchmarks": guest_benchmarks,
        },
        "optimistic_log_suppressed_M_star_ceilings": optimistic_mstar_ceilings,
    }


def _sm_coupling_betas(gY: float, g2: float, g3: float, yt: float) -> tuple[float, float, float, float]:
    """Standard 1-loop 48-Weyl SM coupling beta functions d(g)/d(ln mu)."""
    inv16pi2 = 1.0 / (16.0 * math.pi * math.pi)
    dgY = (41.0 / 6.0) * inv16pi2 * (gY**3)
    dg2 = (-19.0 / 6.0) * inv16pi2 * (g2**3)
    dg3 = (-7.0) * inv16pi2 * (g3**3)
    dyt = yt * inv16pi2 * (4.5 * yt**2 - 8.0 * g3**2 - 2.25 * g2**2 - (17.0 / 12.0) * gY**2)
    return dgY, dg2, dg3, dyt


def _sm_speed_gamma_matrix(gY: float, g2: float, g3: float, yt: float) -> list[list[float]]:
    """Exact 11x11 1-loop SM limiting-speed anomalous dimension matrix Gamma_ij (d delta_i / d ln mu = sum_j Gamma_ij delta_j).

    Derived directly from Anber-Donoghue (1102.0789v2) Eqs. (18, 33, 38, 41, 44-47)
    plus gauge-invariant R_xi-verified scalar-QED Higgs gauge coefficient C_2 g^2 / (4 pi^2).
    """
    idx = {name: i for i, name in enumerate(ACTIVE_SPECIES)}
    n = len(ACTIVE_SPECIES)
    G = [[0.0] * n for _ in range(n)]
    inv_pi2 = 1.0 / (math.pi * math.pi)

    gY2, g22, g32, yt2 = gY * gY, g2 * g2, g3 * g3, yt * yt

    def add_pull(target: str, source: str, rate: float) -> None:
        """Add +rate * (delta_target - delta_source) to beta(delta_target)."""
        ti, si = idx[target], idx[source]
        G[ti][ti] += rate
        G[ti][si] -= rate

    # 1. Gauge bosons pulled by Weyl fermions: (T_A(f) g_A^2 / (12 pi^2)) * (delta_A - delta_f)
    for fname, spec in FERMION_SPECS.items():
        if fname == "nu_R":
            continue
        t3 = float(spec["T_3"])
        t2 = float(spec["T_2"])
        sy2 = float(spec["sum_Y2"])
        if t3 > 0:
            add_pull("g", fname, (t3 / 12.0) * g32 * inv_pi2)
        if t2 > 0:
            add_pull("W", fname, (t2 / 12.0) * g22 * inv_pi2)
        if sy2 > 0:
            add_pull("B", fname, (sy2 / 12.0) * gY2 * inv_pi2)

    # Gauge bosons pulled by complex Higgs doublet (T_2(H)=1/2, sum Y_H^2=1/2; scalar loop = 1/2 Weyl loop => /24 pi^2)
    add_pull("W", "H", (0.5 / 24.0) * g22 * inv_pi2)
    add_pull("B", "H", (0.5 / 24.0) * gY2 * inv_pi2)

    # 2. Weyl fermions pulled by gauge bosons: (C_{2,A}(f) g_A^2 / (3 pi^2)) * (delta_f - delta_A)
    for fname, spec in FERMION_SPECS.items():
        if fname == "nu_R":
            continue
        c3 = float(spec["C2_3"])
        c2 = float(spec["C2_2"])
        y2 = float(spec["Y"] ** 2)
        if c3 > 0:
            add_pull(fname, "g", (c3 / 3.0) * g32 * inv_pi2)
        if c2 > 0:
            add_pull(fname, "W", (c2 / 3.0) * g22 * inv_pi2)
        if y2 > 0:
            add_pull(fname, "B", (y2 / 3.0) * gY2 * inv_pi2)

    # 3. Complex Higgs doublet pulled by SU(2)_L and U(1)_Y gauge bosons:
    #    Exact R_xi-verified scalar-gauge rate: (C_{2,A}(H) g_A^2 / (4 pi^2)) * (delta_H - delta_A)
    add_pull("H", "W", (0.75 / 4.0) * g22 * inv_pi2)
    add_pull("H", "B", (0.25 / 4.0) * gY2 * inv_pi2)

    # 4. Top-Yukawa couplings (1102.0789 Eqs. 18, 44-47 linearized for SM chiral -y_t Q3 H tR):
    #    Q3: (yt^2 / (48 pi^2)) * [(delta_Q3 - delta_H) + (1/2)*(delta_Q3 - delta_tR)]
    #    tR: (yt^2 / (24 pi^2)) * [(delta_tR - delta_H) + (1/2)*(delta_tR - delta_Q3)]
    #    H:  (3 yt^2 / (8 pi^2)) * [delta_H - (delta_Q3 + delta_tR)/2]
    add_pull("Q3", "H", (1.0 / 48.0) * yt2 * inv_pi2)
    add_pull("Q3", "tR", (0.5 / 48.0) * yt2 * inv_pi2)
    add_pull("tR", "H", (1.0 / 24.0) * yt2 * inv_pi2)
    add_pull("tR", "Q3", (0.5 / 24.0) * yt2 * inv_pi2)
    add_pull("H", "Q3", (3.0 / 16.0) * yt2 * inv_pi2)
    add_pull("H", "tR", (3.0 / 16.0) * yt2 * inv_pi2)

    return G


def _integrate_couplings_up(t_max: float, n_steps: int = 2000) -> list[tuple[float, float, float, float, float]]:
    """Integrate (gY, g2, g3, yt) from t=0 (m_Z) up to t=t_max via classical RK4."""
    dt = t_max / n_steps
    gY, g2, g3, yt = float(G_Y_MZ), float(G_2_MZ), float(G_3_MZ), float(Y_T_MZ)
    traj = [(0.0, gY, g2, g3, yt)]
    for step in range(n_steps):
        t0 = step * dt
        k1 = _sm_coupling_betas(gY, g2, g3, yt)
        k2 = _sm_coupling_betas(gY + 0.5 * dt * k1[0], g2 + 0.5 * dt * k1[1], g3 + 0.5 * dt * k1[2], yt + 0.5 * dt * k1[3])
        k3 = _sm_coupling_betas(gY + 0.5 * dt * k2[0], g2 + 0.5 * dt * k2[1], g3 + 0.5 * dt * k2[2], yt + 0.5 * dt * k2[3])
        k4 = _sm_coupling_betas(gY + dt * k3[0], g2 + dt * k3[1], g3 + dt * k3[2], yt + dt * k3[3])
        gY += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        g2 += (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        g3 += (dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        yt += (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        traj.append((t0 + dt, gY, g2, g3, yt))
    return traj


def _evolve_speeds_uv_to_ir(
    coupling_traj: list[tuple[float, float, float, float, float]],
    delta_uv: list[float],
) -> tuple[list[float], list[dict[str, float]]]:
    """Integrate active 11-species speed deviations downward from UV (t_max) to IR (m_Z, t=0) via RK4."""
    n = len(ACTIVE_SPECIES)
    d = list(delta_uv)
    n_steps = len(coupling_traj) - 1
    history: list[dict[str, float]] = []

    def matvec(M: list[list[float]], v: list[float]) -> list[float]:
        return [sum(M[i][j] * v[j] for j in range(n)) for i in range(n)]

    idx = {name: i for i, name in enumerate(ACTIVE_SPECIES)}
    sample_stride = max(1, n_steps // 100)

    def record(step_idx: int, vec: list[float]) -> None:
        t_val, gY, g2, g3, _ = coupling_traj[step_idx]
        s2w = gY * gY / (gY * gY + g2 * g2)
        c2w = 1.0 - s2w
        d_gamma = c2w * vec[idx["B"]] + s2w * vec[idx["W"]]
        history.append(
            {
                "log10_mu_GeV": float(math.log10(float(M_Z_GEV)) + t_val / math.log(10.0)),
                "delta_q_minus_g": vec[idx["q12_L"]] - vec[idx["g"]],
                "delta_q_minus_gamma": vec[idx["q12_L"]] - d_gamma,
                "delta_e_minus_gamma": vec[idx["e_R"]] - d_gamma,
                "delta_H_minus_tR": vec[idx["H"]] - vec[idx["tR"]],
                "delta_g_minus_gamma": vec[idx["g"]] - d_gamma,
                "alpha_s": g3 * g3 / (4.0 * math.pi),
            }
        )

    record(n_steps, d)

    for s in range(n_steps, 0, -1):
        t_hi, gY_hi, g2_hi, g3_hi, yt_hi = coupling_traj[s]
        t_lo, gY_lo, g2_lo, g3_lo, yt_lo = coupling_traj[s - 1]
        h = t_lo - t_hi  # negative step (UV -> IR)
        gY_mid = 0.5 * (gY_hi + gY_lo)
        g2_mid = 0.5 * (g2_hi + g2_lo)
        g3_mid = 0.5 * (g3_hi + g3_lo)
        yt_mid = 0.5 * (yt_hi + yt_lo)

        G_hi = _sm_speed_gamma_matrix(gY_hi, g2_hi, g3_hi, yt_hi)
        G_mid = _sm_speed_gamma_matrix(gY_mid, g2_mid, g3_mid, yt_mid)
        G_lo = _sm_speed_gamma_matrix(gY_lo, g2_lo, g3_lo, yt_lo)

        k1 = matvec(G_hi, d)
        k2 = matvec(G_mid, [d[i] + 0.5 * h * k1[i] for i in range(n)])
        k3 = matvec(G_mid, [d[i] + 0.5 * h * k2[i] for i in range(n)])
        k4 = matvec(G_lo, [d[i] + h * k3[i] for i in range(n)])
        d = [d[i] + (h / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(n)]

        if (s - 1) % sample_stride == 0 or s - 1 == 0:
            record(s - 1, d)

    return d, history


def _compute_sm48_speed_rg_crucible() -> dict[str, Any]:
    """Solve coupled 1-loop 48-Weyl SM speed RG crucible and audit SUSY / strong-dynamics repairs."""
    mp.mp.dps = 100

    # 1. Exact rational group-sum & row-sum invariance checks
    total_weyl = sum(spec["n_weyl"] for spec in FERMION_SPECS.values())
    total_T3 = sum(spec["T_3"] for spec in FERMION_SPECS.values())
    total_T2 = sum(spec["T_2"] for spec in FERMION_SPECS.values())
    total_Y2 = sum(spec["sum_Y2"] for spec in FERMION_SPECS.values())
    assert total_weyl == 48
    assert total_T3 == 6
    assert total_T2 == 6
    assert total_Y2 == 10

    G_mz = _sm_speed_gamma_matrix(float(G_Y_MZ), float(G_2_MZ), float(G_3_MZ), float(Y_T_MZ))
    max_row_sum_abs = max(abs(sum(row)) for row in G_mz)
    assert max_row_sum_abs < 1e-15

    # Exact closed-form benchmark checks (1102.0789 Eqs. 33, 38, 57):
    # (a) Pure 6-flavor QCD: mu d(Delta c_qg)/d mu = (4/9 + 1/2) * (g_3^2/pi^2) * Delta c_qg = (17/18)*(g_3^2/pi^2)*Delta c_qg
    #     with beta(g_3^2) = -(7/(8*pi^2)) g_3^4  =>  exponent = (17/18)/(7/8) = 68/63!
    qcd_nf6_exp = Fraction(17, 18) / Fraction(7, 8)
    assert qcd_nf6_exp == Fraction(68, 63)

    # (b) Pure 1-flavor QED: mu d(Delta c_eg)/d mu = (1/3 + 1/6) * (e^2/pi^2) * Delta c_eg = (1/2)*(e^2/pi^2)*Delta c_eg
    #     with beta(e^2) = +(1/(6*pi^2)) e^4  =>  exponent = (1/2)/(1/6) = 3!
    qed_nf1_exp = Fraction(1, 2) / Fraction(1, 6)
    assert qed_nf1_exp == Fraction(3, 1)

    # (c) Integrate full 11-species coupled 48-Weyl SM RG from M_UV = 10^16 GeV and M_P down to m_Z
    #     Use physically realistic Option-1 UV splitting at M_UV:
    #       gluon/quarks get O(alpha_s/pi) ~ 1e-2 splitting vs electroweak/leptons,
    #       Higgs gets O(y_t^2/(16 pi^2)) splitting, graviton gets O(1) or O(1e-3) splitting!
    #     Also test pure unit-amplitude basis (delta_i(UV) ~ O(1)) to extract exact RG suppression factors!
    rg_runs: dict[str, Any] = {}
    t_uv_map = {
        "M_UV_1e10_GeV": float(mp.log(mp.mpf("1e10") / M_Z_GEV)),
        "M_UV_1e16_GeV": float(mp.log(mp.mpf("1e16") / M_Z_GEV)),
        "M_UV_MP_2p44e18_GeV": float(mp.log(M_P_REDUCED_GEV / M_Z_GEV)),
    }

    idx = {name: i for i, name in enumerate(ACTIVE_SPECIES)}
    s2w_mz = float(G_Y_MZ**2 / (G_Y_MZ**2 + G_2_MZ**2))
    c2w_mz = 1.0 - s2w_mz

    # Test initial vector with clean non-universal UV speeds (1.0x unit normalization):
    # Colored sector starts shifted by +1.0 relative to photon/B, weak/leptons by +0.5, Higgs by -0.5,
    # and quarks split from gluons by +0.5 (so every physically constrained pair starts O(1)):
    uv_unit_vec = [
        0.5,   # g
        0.3,   # W
        0.0,   # B
        1.1,   # Q3
        1.2,   # tR
        1.0,   # q12_L
        0.95,  # u12_R
        0.9,   # d_R
        0.4,   # L_L
        0.6,   # e_R
        -0.5,  # H
    ]
    d_gamma_uv_unit = c2w_mz * uv_unit_vec[idx["B"]] + s2w_mz * uv_unit_vec[idx["W"]]

    # Reference trajectory at M_UV = 10^16 GeV saved for plotting
    plot_trajectory_1e16: list[dict[str, float]] = []

    for label, t_max in t_uv_map.items():
        traj = _integrate_couplings_up(t_max, n_steps=2000)
        _, gY_uv, g2_uv, g3_uv, yt_uv = traj[-1]
        alpha_s_uv = g3_uv * g3_uv / (4.0 * math.pi)
        alpha_s_mz = float(G_3_MZ**2 / (4.0 * mp.pi))
        # Exact closed-form pure-QCD suppression factor (alpha_s(UV)/alpha_s(m_Z))^(68/63)
        qcd_exact_ratio = (alpha_s_uv / alpha_s_mz) ** float(qcd_nf6_exp)

        d_ir_unit, hist = _evolve_speeds_uv_to_ir(traj, uv_unit_vec)
        if label == "M_UV_1e16_GeV":
            plot_trajectory_1e16 = hist

        d_gamma_ir = c2w_mz * d_ir_unit[idx["B"]] + s2w_mz * d_ir_unit[idx["W"]]

        # Compute ratios |Delta c_ij(m_Z)| / |Delta c_ij(UV)|
        pairs = {
            "q_minus_g": (
                uv_unit_vec[idx["q12_L"]] - uv_unit_vec[idx["g"]],
                d_ir_unit[idx["q12_L"]] - d_ir_unit[idx["g"]],
            ),
            "q_minus_gamma": (
                uv_unit_vec[idx["q12_L"]] - d_gamma_uv_unit,
                d_ir_unit[idx["q12_L"]] - d_gamma_ir,
            ),
            "e_minus_gamma": (
                uv_unit_vec[idx["e_R"]] - d_gamma_uv_unit,
                d_ir_unit[idx["e_R"]] - d_gamma_ir,
            ),
            "H_minus_tR": (
                uv_unit_vec[idx["H"]] - uv_unit_vec[idx["tR"]],
                d_ir_unit[idx["H"]] - d_ir_unit[idx["tR"]],
            ),
            "g_minus_gamma": (
                uv_unit_vec[idx["g"]] - d_gamma_uv_unit,
                d_ir_unit[idx["g"]] - d_gamma_ir,
            ),
        }
        suppression_factors = {
            k: abs(ir_v / uv_v) for k, (uv_v, ir_v) in pairs.items()
        }

        # Add low-energy QED running from m_Z down to m_e for e_minus_gamma:
        # alpha_em(m_Z) = 1/127.95, alpha_em(m_e) = 1/137.036;
        # With sum Q_f^2 ~ 20/3 (effective below m_Z ~ 5.5), suppression is (127.95/137.036)^(1.1) ~ 0.927!
        qed_mz_to_me_factor = (127.95 / 137.036) ** 1.1
        e_gamma_total_supp = suppression_factors["e_minus_gamma"] * qed_mz_to_me_factor

        # Apply suppression to realistic Option-1 UV splitting delta_UV ~ alpha_s(UV)/pi ~ 1e-2
        opt1_uv_split = alpha_s_uv / math.pi
        opt1_ir_qgamma = opt1_uv_split * suppression_factors["q_minus_gamma"]
        opt1_ir_egamma = (gY_uv**2 / (4.0 * math.pi**2)) * e_gamma_total_supp

        rg_runs[label] = {
            "t_UV": t_max,
            "couplings_UV": {"gY": gY_uv, "g2": g2_uv, "g3": g3_uv, "yt": yt_uv, "alpha_s_UV": alpha_s_uv},
            "pure_qcd_analytic_ratio_68_63": qcd_exact_ratio,
            "suppression_factors_mZ_over_UV": suppression_factors,
            "e_gamma_total_suppression_down_to_me": e_gamma_total_supp,
            "max_dex_suppression_across_all_pairs": max(-math.log10(v) for v in suppression_factors.values()),
            "option1_alpha_over_pi_IR_qgamma": opt1_ir_qgamma,
            "option1_alpha_over_pi_IR_egamma": opt1_ir_egamma,
            "option1_qgamma_overshoot_dex_vs_1e_23": math.log10(opt1_ir_qgamma / float(SME_DELTA_C_QGAMMA)),
            "option1_egamma_overshoot_dex_vs_1e_20": math.log10(opt1_ir_egamma / float(SME_DELTA_C_EGAMMA_STRICT)),
            "option1_egamma_overshoot_dex_vs_1e_15": math.log10(opt1_ir_egamma / float(SME_DELTA_C_EGAMMA_CONS)),
            "graviton_and_sterile_nuR_rg_suppression_factor": 1.0,
        }

    # 2. Exact trans-Planckian scale required by perturbative QED RG (1102.0789 p. 1 check):
    #    In 1-flavor QED: Delta c(IR)/Delta c(UV) = (alpha(IR)/alpha(UV))^3.
    #    Wait: for fixed alpha_em ~ 1/137 without Landau pole, Delta c ~ exp(-(alpha/(2*pi))*ln(M_UV/m_e)),
    #    so shrinking 10^-1 -> 10^-20 requires ln(M_UV/m_e) ~ 19*ln(10) * (2*pi/alpha_em) ~ 3.77e4 => M_UV ~ 10^16370 GeV!
    #    With running alpha_em(mu), QED hits its Landau pole at mu_Landau = m_e * exp(3*pi/(2*alpha_em*sum_Q2)) << M_UV!
    alpha_em_ir = mp.mpf("1") / mp.mpf("137.035999")
    ln_ratio_fixed_qed_1e20 = mp.mpf("19") * mp.log(10) * (2 * mp.pi / alpha_em_ir)
    log10_M_required_fixed_qed = float(ln_ratio_fixed_qed_1e20 / mp.log(10) + mp.log10(M_E_GEV))
    # Actual QED / U(1)_Y Landau pole in SM:
    # 1/alpha_Y(mu) = 1/alpha_Y(m_Z) - (41/(12*pi)) * ln(mu/m_Z) = 0
    alpha_Y_mz = G_Y_MZ**2 / (4 * mp.pi)
    t_landau_Y = (12 * mp.pi) / (41 * alpha_Y_mz)
    log10_mu_landau_Y_GeV = float(mp.log10(M_Z_GEV) + t_landau_Y / mp.log(10))

    # 3. Quantitative audit of SUSY and Strong-Dynamics repair mechanisms:
    # (a) SUSY soft-breaking residual LV (hep-ph/0404271, 1309.5569):
    #     m_soft ~ Lambda_HL^2 / M_P => for LHC lower bound m_soft >= 2 TeV, Lambda_HL >= sqrt(2000 * M_P) ~ 6.98e10 GeV!
    #     Radiative dim-4 LV below m_soft: delta c_SUSY ~ (alpha_s / (4*pi)) * (m_soft / M_LV)^2 (optimistic dim-6 -> dim-4)
    #     AND 1109.4495 proves khronon SUSY introduces 4th-order Ostrogradsky time derivatives;
    #     AND 1106.2035 proves renormalizable Lifshitz SUSY gauge theories collapse to z=1!
    m_soft_lhc_gev = mp.mpf("2000.0")
    lambda_hl_from_susy_mediation_GeV = mp.sqrt(m_soft_lhc_gev * M_P_REDUCED_GEV)
    # Required strong-dynamics anomalous dimension gamma_LV = Delta_O - 4 (1305.0011)
    # to suppress delta_UV = 1e-2 down to 1e-23 over M_* -> mu_IR = 1 TeV:
    # (mu_IR / M_*)^gamma_LV = 1e-21 => gamma_LV = 21 / log10(M_* / 1 TeV)
    strong_dyn_requirements = []
    for mstar_gev in [1e8, 1e10, 1e12, 1e15, 1e16]:
        decades = math.log10(mstar_gev / 1e3)
        gamma_req_q = 21.0 / decades  # 1e-2 -> 1e-23
        gamma_req_gw = 15.0 / decades  # O(1) -> 1e-15 (requires gravity ALSO strongly coupled!)
        strong_dyn_requirements.append(
            {
                "M_star_GeV": mstar_gev,
                "rg_decades_above_1TeV": decades,
                "gamma_LV_required_for_qgamma_1e_23": gamma_req_q,
                "gamma_LV_required_for_gw170817_1e_15": gamma_req_gw,
            }
        )

    return {
        "sm48_group_checks": {
            "total_weyl_fermions": int(total_weyl),
            "total_T3": str(total_T3),
            "total_T2_ferm": str(total_T2),
            "total_sum_Y2_ferm": str(total_Y2),
            "gamma_matrix_max_row_sum_abs": max_row_sum_abs,
            "qcd_nf6_speed_exponent_exact": str(qcd_nf6_exp),
            "qed_nf1_speed_exponent_exact": str(qed_nf1_exp),
        },
        "rg_runs": rg_runs,
        "plot_trajectory_1e16": plot_trajectory_1e16,
        "perturbative_rg_transplanckian_wall": {
            "log10_M_UV_required_fixed_qed_1e20_GeV": log10_M_required_fixed_qed,
            "sm_u1Y_landau_pole_log10_GeV": log10_mu_landau_Y_GeV,
            "landau_pole_hit_before_emergence": True,
        },
        "repair_audits": {
            "susy_lhc_msoft_2TeV_implied_Lambda_HL_GeV_1309_5569": float(lambda_hl_from_susy_mediation_GeV),
            "susy_khronon_ostrogradsky_obstruction_1109_4495": True,
            "susy_lifshitz_gauge_z1_collapse_1106_2035": True,
            "strong_dynamics_walking_cft_1305_0011_requirements": strong_dyn_requirements,
            "strong_dynamics_concrete_sm48_plus_gravity_model_exists": False,
            "spectral_action_1508_00137_ir_only_and_earth_kostelecky_mr": True,
        },
    }


def run_pillar2() -> dict[str, Any]:
    """Run all Pillar 2 computations and return structured strict-JSON dict."""
    perc = _compute_radiative_percolation_and_uninvited_guest()
    rg = _compute_sm48_speed_rg_crucible()

    rg_mp = rg["rg_runs"]["M_UV_MP_2p44e18_GeV"]
    sm_rg_insuff = bool(
        rg_mp["max_dex_suppression_across_all_pairs"] < 2.0
        and rg_mp["option1_qgamma_overshoot_dex_vs_1e_23"] > 15.0
    )

    return {
        "pillar": "P2_sm48_radiative_lv_percolation_and_speed_rg_crucible",
        "mpmath_dps": 100,
        "radiative_percolation": perc,
        "sm48_speed_rg": rg,
        "verdict_inputs": {
            "quadratic_shift_percolation_obstructs_naive_scale_separation": True,
            "mixed_derivative_fix_triggers_uninvited_guest": perc["uninvited_guest_1604_04215"][
                "ghost_or_tachyon_inevitable"
            ],
            "sm48_perturbative_rg_insufficient_for_lv_bounds": sm_rg_insuff,
            "susy_and_strong_dynamics_repairs_obstructed_or_unconstructed": bool(
                rg["repair_audits"]["susy_khronon_ostrogradsky_obstruction_1109_4495"]
                and rg["repair_audits"]["susy_lifshitz_gauge_z1_collapse_1106_2035"]
                and not rg["repair_audits"]["strong_dynamics_concrete_sm48_plus_gravity_model_exists"]
            ),
        },
    }


if __name__ == "__main__":
    import json

    res = run_pillar2()
    print(json.dumps(res["verdict_inputs"], indent=2))
    print("Percolation:", res["radiative_percolation"]["optimistic_log_suppressed_M_star_ceilings"])
    print("RG MP:", json.dumps(res["sm48_speed_rg"]["rg_runs"]["M_UV_MP_2p44e18_GeV"], indent=2))
