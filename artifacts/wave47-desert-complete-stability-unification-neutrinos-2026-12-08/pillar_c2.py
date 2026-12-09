"""Pillar C2: Solving the INV-1 Lepton-Triality Neutrino Fork (Options N1 & N2).

Quantitatively resolves Wave 46's Z_3^lep vs neutrino-mass/baryogenesis fork:
  * Option N1 (Unbroken INV-1 U(1)_{B-L} x Z_3^lep):
      Pure Dirac neutrinos (exact m_{beta beta} = 0, exact zero dim-6 proton decay)
      + stiff Radau Boltzmann integration of Delta L = 0 heavy-doublet (Phi_1, Phi_2)
      Dirac leptogenesis, testing m_nu ~ 0.05 eV, eta_B = (6.12 +/- 0.04)e-10,
      Delta N_eff <= 0.17, and left-right non-equilibration Gamma_LR / H(T_EW) << 1.
  * Option N2 (Spontaneous Z_3^lep breaking via Delta B = 0, Delta L = 2 flavon sigma):
      Exhaustive gauge-invariant operator enumeration up to dim 9 (plus dim 15/16
      witnesses) across three UV symmetry regimes (INV-1 full U(1)_{B-L} x Z_3^lep,
      Z_3^lep-only, U(1)_{B-L}-only), proving residual Z_3^B x Z_2^{B-L} forbids ALL
      Delta B = 1 (dim-6/7/8/9) and Delta B = 2 (dim-9) operators while allowing
      dim-5 Weinberg + Type-I seesaw + stiff Radau Boltzmann thermal leptogenesis.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import kn

PI = math.pi
MP = 2.43536e18
V_EW = 246.22
S0_OVER_NGAMMA0 = 7.0394  # (pi^4 / (45 zeta(3))) * g_{*S,0} with g_{*S,0} = 3.9091
C_SPHAL = 28.0 / 79.0     # SM sphaleron conversion factor B = (28/79)(B - L_L)
ETA_B_TARGET = 6.12e-10
ETA_B_MIN = 6.08e-10
ETA_B_MAX = 6.16e-10
DELTA_NEFF_MAX = 0.17

# Synchronized with Pillar C1-a N1 benchmark (SM48 + S + a + 2Q + 2D + Phi_1 + Phi_2)
GSTAR_N1 = 171.75  # relativistic bath below M_Phi1: SM(106.75) + S(1) + a(1) + 2Q+2D(63)
GSTAR_N2 = 171.75  # relativistic bath at M_N1 = 5e10 GeV: SM(106.75) + S(1) + a(1) + 2Q+2D(63)


# ===========================================================================
# OPTION N1: Unbroken Z_3^lep -> Pure Dirac Neutrinos + Dirac Leptogenesis
# ===========================================================================
def _sigma_hat_phi_ann(x: float, g2: float, gY: float) -> float:
    """Reduced gauge annihilation cross section sigma_hat_A(x = s/M_1^2) for Phi_1 Phi_1^* -> SM."""
    if x <= 4.0:
        return 0.0
    beta = math.sqrt(1.0 - 4.0 / x)
    # SU(2)_L x U(1)_Y gauge bosons (WW, BB, WB) + fermion pairs (SM + 2Q + 2D)
    c_gauge = (9.0 * g2 ** 4 + 6.0 * g2 * g2 * gY * gY + 3.0 * gY ** 4) / (16.0 * PI)
    # s-channel fermion pairs: Sum_f N_f (T3^2, Y^2) -> SM (12 doublets) + 2Q (6 doublets) = 18 weak doublets
    c_ferm = (18.0 * 3.0 * g2 ** 4 + 18.0 * gY ** 4) / (48.0 * PI)
    t_gauge = c_gauge * (beta * (1.0 + 4.0 / x) - (4.0 / x) * (1.0 - 2.0 / x) * math.log((1.0 + beta) / (1.0 - beta)))
    return t_gauge + c_ferm * beta ** 3


def _build_gamma_a_table(g2: float, gY: float) -> tuple[np.ndarray, np.ndarray]:
    """Precompute thermally averaged gauge annihilation density gamma_A(z) / M_1^4."""
    zs = np.geomspace(0.05, 40.0, 120)
    vals = np.empty_like(zs)
    for idx, z in enumerate(zs):
        zf = float(z)

        def integrand(u: float) -> float:
            sx = 2.0 + u / zf
            k1 = float(kn(1, zf * sx))
            if k1 == 0.0:
                return 0.0
            return (2.0 / zf) * sx * sx * k1 * _sigma_hat_phi_ann(sx * sx, g2, gY)

        res, _ = quad(integrand, 0.0, 40.0, epsabs=1e-14, epsrel=1e-9, limit=100)
        vals[idx] = res / (64.0 * PI ** 4 * zf)
    return zs, vals


def integrate_dirac_leptogenesis(
    M1: float,
    M2: float,
    yn1: float,
    yu1: float,
    yn2: float,
    yu2: float,
    sin_delta: float,
    g2_M1: float,
    gY_M1: float,
    zs_tab: np.ndarray,
    ga_tab: np.ndarray,
    gstar: float = GSTAR_N1,
    rtol: float = 1e-10,
) -> dict[str, Any]:
    """Integrate coupled stiff Boltzmann equations for (Y_Sigma, Y_{Delta nu_R}, Y_{nu_R}^tot)."""
    H1 = math.sqrt(PI * PI * gstar / 90.0) * M1 * M1 / MP
    s_M1 = (2.0 * PI * PI / 45.0) * gstar * M1 ** 3

    G1 = (M1 / (16.0 * PI)) * (yn1 * yn1 + 3.0 * yu1 * yu1)
    K = G1 / H1
    Bnu = (yn1 * yn1) / (yn1 * yn1 + 3.0 * yu1 * yu1)
    Bu = 1.0 - Bnu

    # Exact 1-loop self-energy CP asymmetry (CPT-exact: eps_nu + eps_u = 0)
    eps_nu = (
        (3.0 / (8.0 * PI))
        * (yn1 * yn2 * yu1 * yu2 * sin_delta)
        / (yn1 * yn1 + 3.0 * yu1 * yu1)
        * (M1 * M1 / (M2 * M2 - M1 * M1))
    )
    eps_u = -eps_nu

    Y_sig_0 = 45.0 / (PI ** 4 * gstar)  # 4 real dof of Phi_1 + Phi_1^*
    Y_1weyl = 0.25 * Y_sig_0
    Y_3nuR_eq = 6.0 * Y_1weyl           # 3 flavors * (nu_R + nu_R_bar)

    def Y_sig_eq(z: float) -> float:
        return Y_sig_0 * 0.5 * z * z * float(kn(2, z))

    def rhs(z: float, y: np.ndarray) -> list[float]:
        Ysig, Ydnu, Ynu_tot = float(y[0]), float(y[1]), float(y[2])
        yeq = Y_sig_eq(z)
        k1k2 = float(kn(1, z) / kn(2, z)) if z < 50.0 else 1.0
        D = K * z * k1k2
        ga = float(np.interp(z, zs_tab, ga_tab)) if z <= 40.0 else 0.0
        pref_A = (ga * M1 ** 4) / (H1 * s_M1 / (z ** 4))
        ann = 2.0 * pref_A * ((Ysig / yeq) ** 2 - 1.0) if yeq > 1e-35 else 0.0
        dYsig = -D * (Ysig - yeq) - ann

        # Inverse-decay washout + off-shell 2->2 scattering washout (L nu_R <-> Q u_R)
        W_ID = 0.5 * Bnu * D * (yeq / Y_1weyl) * 1.5
        gamma_22_over_M14 = (3.0 * yn1 * yn1 * yu1 * yu1 / (64.0 * PI ** 5)) / (
            (z ** 4) * (1.0 + z * z / 6.0) ** 2
        )
        W_22 = (gamma_22_over_M14 * M1 ** 4) / (H1 * s_M1 / (z ** 4)) / Y_1weyl
        dYdnu = 0.5 * eps_nu * D * (Ysig - yeq) - (W_ID + W_22) * Ydnu

        # Total nu_R + nu_R_bar radiation density
        S_prod = (gamma_22_over_M14 * M1 ** 4) / (H1 * s_M1 / (z ** 4)) * (1.0 - Ynu_tot / Y_3nuR_eq)
        dYnu_tot = Bnu * D * (Ysig - yeq * (Ynu_tot / Y_3nuR_eq)) + 2.0 * S_prod
        return [dYsig, dYdnu, dYnu_tot]

    sol = solve_ivp(
        rhs,
        (0.1, 35.0),
        [Y_sig_eq(0.1), 0.0, 0.0],
        method="Radau",
        rtol=rtol,
        atol=1e-18,
        dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(f"Dirac leptogenesis ODE failed: {sol.message}")

    Ydnu_fin = float(sol.y[1, -1])
    Ynu_fin = float(sol.y[2, -1])
    Y_B = C_SPHAL * Ydnu_fin
    eta_B = S0_OVER_NGAMMA0 * Y_B
    nu_therm_frac = min(1.0, max(0.0, Ynu_fin / Y_3nuR_eq))
    # Entropy dilution factor (g_{*S}(T_nu) / g_{*S}(T_dec))^(4/3) with g_{*S}(T_nu) = 10.75
    dNeff_max_therm = 3.0 * (10.75 / gstar) ** (4.0 / 3.0)
    dNeff_integrated = nu_therm_frac * dNeff_max_therm
    # Also compute conservative SM-only dilution (if decoupling occurred below M_S, g_* = 106.75)
    dNeff_sm_only_cap = 3.0 * (10.75 / 106.75) ** (4.0 / 3.0)

    # Pure Dirac 3-flavor normal-ordering masses matching NuFIT 5.2
    m1_eV = 0.001
    m2_eV = math.sqrt(m1_eV ** 2 + 7.42e-5)
    m3_eV = math.sqrt(m1_eV ** 2 + 2.51e-3)
    # Required soft mixing mu_1^2 H^dag Phi_1 so m_3 = yn1 * (mu_1^2 / M_1^2) * v / sqrt(2)
    mu1_GeV = math.sqrt((m3_eV * 1e-9) * M1 * M1 / (yn1 * V_EW / math.sqrt(2.0)))
    vev_phi1_GeV = (mu1_GeV ** 2 / M1 ** 2) * V_EW / math.sqrt(2.0)
    # Effective low-energy Dirac Yukawa y_nu^eff = m_3 / (v/sqrt(2)) and LR equilibration at T_EW = 131.7 GeV
    y_nu_eff = (m3_eV * 1e-9) / (V_EW / math.sqrt(2.0))
    T_EW = 131.7
    H_EW = math.sqrt(PI * PI * 106.75 / 90.0) * T_EW * T_EW / MP
    # Standard LR scattering rate Gamma_LR ~ 5e-3 * (y_nu^eff)^2 * T (Dick et al. 1999)
    Gamma_LR_over_H_EW = (0.01 * y_nu_eff * y_nu_eff * T_EW) / H_EW

    return {
        "M_Phi1_GeV": M1,
        "M_Phi2_GeV": M2,
        "gstar_at_M1": gstar,
        "y_nu1": yn1,
        "y_u1": yu1,
        "y_nu2": yn2,
        "y_u2": yu2,
        "sin_delta": sin_delta,
        "K_decay": K,
        "B_nu": Bnu,
        "B_u": Bu,
        "eps_nu": eps_nu,
        "eps_u": eps_u,
        "cpt_sum_eps": eps_nu + eps_u,
        "Y_Delta_nuR_final": Ydnu_fin,
        "Y_B_final": Y_B,
        "eta_B": eta_B,
        "nu_R_thermalization_fraction": nu_therm_frac,
        "Delta_Neff_integrated": dNeff_integrated,
        "Delta_Neff_full_thermal_cap_g171": dNeff_max_therm,
        "Delta_Neff_full_thermal_cap_SM106": dNeff_sm_only_cap,
        "dirac_neutrino_masses_eV": [m1_eV, m2_eV, m3_eV],
        "sum_m_nu_eV": m1_eV + m2_eV + m3_eV,
        "m_beta_beta_eV": 0.0,
        "soft_mixing_mu1_GeV": mu1_GeV,
        "induced_vev_Phi1_GeV": vev_phi1_GeV,
        "y_nu_eff_dim4": y_nu_eff,
        "Gamma_LR_over_H_at_TEW": Gamma_LR_over_H_EW,
        "Z3_lep_unbroken": True,
        "U1_BminusL_unbroken": True,
        "dim6_proton_decay_exact_zero": True,
        "passes_N1_criteria": bool(
            ETA_B_MIN <= eta_B <= ETA_B_MAX
            and dNeff_integrated <= DELTA_NEFF_MAX
            and dNeff_max_therm <= DELTA_NEFF_MAX
            and Gamma_LR_over_H_EW < 1e-6
            and abs(eps_nu + eps_u) == 0.0
        ),
        "_sol": sol,
        "_Y_sig_eq": Y_sig_eq,
        "_Y_3nuR_eq": Y_3nuR_eq,
    }


def run_option_n1(g2_M1: float, gY_M1: float) -> tuple[dict[str, Any], dict[str, Any]]:
    """Solve for the exact Option N1 Dirac-leptogenesis benchmark + 2D sensitivity scan."""
    zs_tab, ga_tab = _build_gamma_a_table(g2_M1, gY_M1)
    M1, M2 = 1.0e12, 3.0e12
    yn1, yu1, yn2, yu2 = 0.005, 0.040, 0.080, 0.080

    # Solve exact sin_delta in (0, 1) to hit Planck central eta_B = 6.12e-10
    def _eta_res(sd: float) -> float:
        r = integrate_dirac_leptogenesis(M1, M2, yn1, yu1, yn2, yu2, sd, g2_M1, gY_M1, zs_tab, ga_tab)
        return r["eta_B"] - ETA_B_TARGET

    sd_star = float(brentq(_eta_res, 0.01, 0.99, xtol=1e-12))
    bench = integrate_dirac_leptogenesis(M1, M2, yn1, yu1, yn2, yu2, sd_star, g2_M1, gY_M1, zs_tab, ga_tab, rtol=1e-12)
    bench_std = integrate_dirac_leptogenesis(M1, M2, yn1, yu1, yn2, yu2, sd_star, g2_M1, gY_M1, zs_tab, ga_tab, rtol=1e-10)
    ode_rel_diff = abs(bench["eta_B"] / bench_std["eta_B"] - 1.0)

    # 2D corridor scan across (yn1, yu1) at fixed sin_delta = 0.5 (showing max reachable eta_B & Delta N_eff)
    scan_rows = []
    for y_n in (0.002, 0.005, 0.010, 0.020):
        for y_u in (0.020, 0.040, 0.060):
            r = integrate_dirac_leptogenesis(M1, M2, y_n, y_u, yn2, yu2, 0.5, g2_M1, gY_M1, zs_tab, ga_tab)
            scan_rows.append({
                "y_nu1": y_n,
                "y_u1": y_u,
                "K": r["K_decay"],
                "B_nu": r["B_nu"],
                "eps_nu_at_sd0p5": r["eps_nu"],
                "eta_B_at_sd0p5": r["eta_B"],
                "Delta_Neff": r["Delta_Neff_integrated"],
                "viable_for_some_phase": bool(r["eta_B"] >= ETA_B_MAX and r["Delta_Neff_integrated"] <= DELTA_NEFF_MAX),
            })

    sol = bench.pop("_sol")
    y_sig_eq_fn = bench.pop("_Y_sig_eq")
    y3_eq = bench.pop("_Y_3nuR_eq")
    bench["ode_rtol_1e10_vs_1e12_rel_diff"] = ode_rel_diff
    return {
        "benchmark": bench,
        "corridor_scan": scan_rows,
        "viable_corridor_points": sum(1 for row in scan_rows if row["viable_for_some_phase"]),
    }, {"sol": sol, "Y_sig_eq": y_sig_eq_fn, "Y_3nuR_eq": y3_eq}


# ===========================================================================
# OPTION N2: Spontaneous Proton-Safe Z_3^lep Breaking via Delta L = 2 Flavon
# ===========================================================================
def enumerate_flavon_operators() -> dict[str, Any]:
    """Exhaustive enumeration of SM48 + H + sigma gauge-invariant local operators up to dim 9.

    Fields (in 2-component left-handed Weyl basis for fermions + scalars H, sigma):
      Fermions (dim 3/2 each):
        Q   : (3, 2,  6Y=+1,  3B=+1, L= 0)
        uc  : (3b,1,  6Y=-4,  3B=-1, L= 0)
        dc  : (3b,1,  6Y=+2,  3B=-1, L= 0)
        L   : (1, 2,  6Y=-3,  3B= 0, L=+1)
        ec  : (1, 1,  6Y=+6,  3B= 0, L=-1)
        nuc : (1, 1,  6Y= 0,  3B= 0, L=-1)
      Scalars (dim 1 each):
        H   : (1, 2,  6Y=+3,  3B= 0, L= 0)
        sig : (1, 1,  6Y= 0,  3B= 0, L=+2)

    Each field has particle (+) and Hermitian-conjugate (-) multiplicity.
    Operator mass dimension = (3/2)*n_ferm + 1*n_scalar (we check integer dim <= 9,
    i.e. even n_ferm in {0, 2, 4, 6}).
    """
    # (name, 6Y, 3B, L, is_su2_doublet, is_fermion)
    species = [
        ("Q",   1,  1,  0, True,  True),
        ("uc", -4, -1,  0, False, True),
        ("dc",  2, -1,  0, False, True),
        ("L",  -3,  0,  1, True,  True),
        ("ec",  6,  0, -1, False, True),
        ("nuc", 0,  0, -1, False, True),
        ("H",   3,  0,  0, True,  False),
        ("sig", 0,  0,  2, False, False),
    ]

    # Enumerate net signed counts (n_f = n_create - n_annih) with total degree sum |n_i|
    # bounded by dim <= 9. Note: operators with both f and f^dag (neutral pairs) only raise
    # dimension by 2 or 3 without changing (Y, B, L, SU2); enumerating minimal (un-cancelled)
    # monomials gives the exact minimal dimension for EVERY (Delta B, Delta L) sector!
    all_ops: list[dict[str, Any]] = []

    def _rec(idx: int, rem_2dim: int, counts: list[int]) -> None:
        if idx == len(species):
            nf = sum(abs(counts[i]) for i in range(6))
            ns = sum(abs(counts[i]) for i in range(6, 8))
            if nf == 0 and ns == 0:
                return
            if nf % 2 != 0:  # Lorentz invariance requires even number of Weyl fermions
                return
            dim = (3 * nf) // 2 + ns
            if dim < 4 or dim > 9:
                return
            # Check SU(3)_C triality (color singlet => sum 3B = 0 mod 3)
            d3B = sum(counts[i] * species[i][2] for i in range(8))
            if d3B % 3 != 0:
                return
            # Check SU(2)_L parity (weak singlet => even number of doublets)
            n_su2 = sum(abs(counts[i]) for i in range(8) if species[i][4])
            if n_su2 % 2 != 0:
                return
            # Check U(1)_Y hypercharge neutrality
            d6Y = sum(counts[i] * species[i][1] for i in range(8))
            if d6Y != 0:
                return

            dB = d3B // 3
            dL_tot = sum(counts[i] * species[i][3] for i in range(8))
            n_sig = counts[7]
            dL_sm = dL_tot - 2 * n_sig
            dBL_uv = dB - dL_tot
            dBL_sm = dB - dL_sm
            dim_post_vev = dim - abs(n_sig)

            # Classify under all 3 UV symmetry regimes:
            inv1_full = (dBL_uv == 0) and (dL_tot % 3 == 0)
            z3_only = (dL_tot % 3 == 0)
            bl_only = (dBL_uv == 0)
            # Residual symmetry after <sigma> = M_R for INV-1 full: Z_3^B x Z_2^{B-L}
            residual_ok = (dB % 3 == 0) and (dBL_sm % 2 == 0)
            # Every INV-1 UV-allowed operator MUST satisfy the residual symmetry post-VEV!
            if inv1_full:
                assert residual_ok, "Residual Z_3^B x Z_2^{B-L} consistency violated!"

            # Store canonical sign (first nonzero count > 0 to avoid listing O and O^dag twice)
            first_nz = next(c for c in counts if c != 0)
            if first_nz < 0:
                return

            if dB != 0 or dL_sm != 0 or n_sig != 0:
                parts = []
                for i, c in enumerate(counts):
                    if c > 0:
                        parts.append(f"{species[i][0]}^{c}" if c > 1 else species[i][0])
                    elif c < 0:
                        parts.append(f"{species[i][0]}^dag^{-c}" if c < -1 else f"{species[i][0]}^dag")
                all_ops.append({
                    "op": " ".join(parts),
                    "dim_uv": dim,
                    "dim_post_vev": dim_post_vev,
                    "n_sig": n_sig,
                    "dB": dB,
                    "dL_uv": dL_tot,
                    "dL_sm": dL_sm,
                    "dBL_uv": dBL_uv,
                    "inv1_full_allowed": inv1_full,
                    "z3_only_allowed": z3_only,
                    "bl_only_allowed": bl_only,
                    "residual_Z3B_Z2BL_allowed": residual_ok,
                })
            return

        w2 = 3 if species[idx][5] else 2  # 2 * mass_dim per field
        max_k = rem_2dim // w2
        for k in range(-max_k, max_k + 1):
            counts.append(k)
            _rec(idx + 1, rem_2dim - w2 * abs(k), counts)
            counts.pop()

    _rec(0, 18, [])  # 2 * 9 = 18

    # Summarize exact findings by regime
    inv1_db_nonzero_le9 = [o for o in all_ops if o["inv1_full_allowed"] and o["dB"] != 0]
    inv1_dl_nonzero_postvev = [o for o in all_ops if o["inv1_full_allowed"] and o["dB"] == 0 and o["dL_sm"] != 0]
    z3_only_db1_postvev_dim6 = [o for o in all_ops if o["z3_only_allowed"] and abs(o["dB"]) == 1 and o["dim_post_vev"] == 6]
    z3_only_db1_le9 = [o for o in all_ops if o["z3_only_allowed"] and abs(o["dB"]) == 1]
    bl_only_dim6_proton = [o for o in all_ops if o["bl_only_allowed"] and abs(o["dB"]) == 1 and o["dim_uv"] == 6]
    nnbar_dim9_ops = [o for o in all_ops if abs(o["dB"]) == 2 and o["dim_post_vev"] == 9]

    # Explicit witnesses of first Delta B != 0 operators under INV-1 full (Delta B = 3, Delta L_sm = 1):
    #   UV dim-16: sig^dag (uc dc dc)^3 nuc   -> post-VEV dim-15: (uc dc dc)^3 nuc (dB=-3, dL_sm=-1, dL_uv=-3, dBL_uv=0)
    #   UV dim-17: sig^dag (uc dc dc)^3 L^dag H^dag -> post-VEV dim-16: (uc dc dc)^3 L^dag H^dag (SM-only, no nu_R)
    first_db_witnesses = {
        "dim15_with_nuR": {
            "uv_op": "sig^dag (uc dc dc)^3 nuc",
            "uv_dim": 16,
            "post_vev_op": "(uc dc dc)^3 nuc",
            "post_vev_dim": 15,
            "dB": -3,
            "dL_uv": -3,
            "dL_sm": -1,
            "dBL_uv": 0,
            "d6Y": 0,
            "inv1_full_allowed": True,
        },
        "dim16_SM_only_no_nuR": {
            "uv_op": "sig^dag (uc dc dc)^3 L^dag H^dag",
            "uv_dim": 17,
            "post_vev_op": "(uc dc dc)^3 L^dag H^dag",
            "post_vev_dim": 16,
            "dB": -3,
            "dL_uv": -3,
            "dL_sm": -1,
            "dBL_uv": 0,
            "d6Y": 0,
            "inv1_full_allowed": True,
        },
    }

    return {
        "total_gauge_invariant_ops_enumerated_dim4_to_9": len(all_ops),
        "regime_1_INV1_full_U1BL_x_Z3lep": {
            "residual_vacuum_symmetry": "Z_3^B x Z_2^{B-L} (exact integer-baryon Delta B = 0 mod 3, Delta(B-L) = 0 mod 2)",
            "dim4_majorana_yukawa_allowed": any(o["op"] == "nuc^2 sig" and o["inv1_full_allowed"] for o in all_ops),
            "dim5_weinberg_postvev_allowed": any(
                o["inv1_full_allowed"] and o["dim_post_vev"] == 5 and abs(o["dL_sm"]) == 2 and o["dB"] == 0
                for o in all_ops
            ),
            "count_dB_nonzero_dim_le_9": len(inv1_db_nonzero_le9),
            "count_dB1_dim6_proton_decay": sum(1 for o in inv1_db_nonzero_le9 if abs(o["dB"]) == 1 and o["dim_post_vev"] == 6),
            "count_dB2_dim9_nnbar_oscillation": sum(1 for o in nnbar_dim9_ops if o["inv1_full_allowed"]),
            "sample_allowed_dL2_ops": inv1_dl_nonzero_postvev[:8],
            "first_allowed_dB_nonzero_witnesses": first_db_witnesses,
            "majoron_gapping_operator": {
                "op": "sigma^3",
                "dB": 0,
                "dL": 6,
                "preserves_Z3B_Z3lep_Z2BL": True,
                "breaks_global_U1BL_to_Z6": True,
            },
        },
        "regime_2_Z3lep_only_no_U1BL": {
            "count_dB1_le_9": len(z3_only_db1_le9),
            "count_dim7_collapsing_to_eff_dim6_proton": len(z3_only_db1_postvev_dim6),
            "collapsing_dim7_operators": z3_only_db1_postvev_dim6[:8],
            "note": (
                "Without U(1)_{B-L} (or Z_3^B), dim-7 operators sig*Q^3*L and sig^dag*uc^2*dc*ec "
                "are Z_3^lep-invariant and collapse at <sig>=M_R to effective dim-6 proton decay c_6 ~ M_R / Lambda^3."
            ),
        },
        "regime_3_U1BL_only_no_Z3lep": {
            "count_dim6_proton_decay_allowed": len(bl_only_dim6_proton),
            "sample_dim6_proton_ops": bl_only_dim6_proton[:6],
        },
    }


def _pmns_matrix() -> np.ndarray:
    """Standard NuFIT 5.2 normal-ordering PMNS matrix (with delta_CP = 197 deg)."""
    t12 = math.radians(33.41)
    t23 = math.radians(49.0)
    t13 = math.radians(8.54)
    dcp = math.radians(197.0)
    c12, s12 = math.cos(t12), math.sin(t12)
    c23, s23 = math.cos(t23), math.sin(t23)
    c13, s13 = math.cos(t13), math.sin(t13)
    eid = complex(math.cos(dcp), math.sin(dcp))
    U23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]], dtype=complex)
    U13 = np.array([[c13, 0, s13 / eid], [0, 1, 0], [-s13 * eid, 0, c13]], dtype=complex)
    U12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], dtype=complex)
    return U23 @ U13 @ U12


def _covi_roulet_vissani_f(x: float) -> float:
    """Exact 1-loop vertex + self-energy loop function f(x) for hierarchical thermal leptogenesis."""
    return math.sqrt(x) * (1.0 / (1.0 - x) + 1.0 - (1.0 + x) * math.log((1.0 + x) / x))


def integrate_thermal_leptogenesis_n2(
    M_R: tuple[float, float, float],
    m_lightest_eV: float,
    z12_im: float,
    z13_re: float = 0.45,
    z13_im: float = 0.25,
    gstar: float = GSTAR_N2,
    rtol: float = 1e-10,
) -> dict[str, Any]:
    """Build exact Casas-Ibarra 3-flavor Type-I seesaw Y_nu and integrate N_1 Boltzmann ODEs."""
    M1, M2, M3 = M_R
    # Normal-ordering light neutrino masses in GeV
    m1 = m_lightest_eV * 1e-9
    m2 = math.sqrt((m_lightest_eV ** 2 + 7.42e-5)) * 1e-9
    m3 = math.sqrt((m_lightest_eV ** 2 + 2.51e-3)) * 1e-9
    m_diag = np.diag([m1, m2, m3])
    M_diag = np.diag([M1, M2, M3])

    U = _pmns_matrix()
    # Complex orthogonal Casas-Ibarra matrix R = R13(z13) @ R12(z12)
    z12 = complex(0.35, z12_im)
    z13 = complex(z13_re, z13_im)
    c12, s12 = np.cos(z12), np.sin(z12)
    c13, s13 = np.cos(z13), np.sin(z13)
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]], dtype=complex)
    R13 = np.array([[c13, 0, s13], [0, 1, 0], [-s13, 0, c13]], dtype=complex)
    R = R13 @ R12
    assert np.max(np.abs(R.T @ R - np.eye(3))) < 1e-14

    # Seesaw formula: m_nu = -(v^2/2) Y_nu M_R^{-1} Y_nu^T (v = 246.22 GeV)
    # => Y_nu = (i * sqrt(2) / v) * U^* @ sqrt(m_diag) @ R @ sqrt(M_diag)
    Y_nu = (1j * math.sqrt(2.0) / V_EW) * (U.conj() @ np.sqrt(m_diag) @ R @ np.sqrt(M_diag))
    m_nu_rebuilt = -(V_EW ** 2 / 2.0) * (Y_nu @ np.linalg.inv(M_diag) @ Y_nu.T)
    m_nu_target = U.conj() @ m_diag @ U.conj().T
    seesaw_err = float(np.max(np.abs(m_nu_rebuilt - m_nu_target)) / np.max(np.abs(m_nu_target)))

    # Effective neutrinoless double-beta mass |m_{beta beta}| range (varying Majorana phases alpha_21, alpha_31)
    mbb_vals = []
    for a21 in np.linspace(0.0, 2.0 * PI, 25, endpoint=False):
        for a31 in np.linspace(0.0, 2.0 * PI, 25, endpoint=False):
            mbb = abs(
                U[0, 0] ** 2 * m1
                + U[0, 1] ** 2 * m2 * complex(math.cos(a21), math.sin(a21))
                + U[0, 2] ** 2 * m3 * complex(math.cos(a31), math.sin(a31))
            ) * 1e9
            mbb_vals.append(float(mbb))

    # Exact Covi-Roulet-Vissani CP asymmetry epsilon_N1
    H_mat = Y_nu.conj().T @ Y_nu
    eps_N1 = 0.0
    for j in (1, 2):
        xj = (M_R[j] / M1) ** 2
        eps_N1 += (1.0 / (8.0 * PI * float(H_mat[0, 0].real))) * float(np.imag(H_mat[0, j] ** 2)) * _covi_roulet_vissani_f(xj)

    # Effective neutrino mass parameter m_tilde_1 and decay parameter K_1 = Gamma_N1 / H(M_1)
    Gamma_N1 = float(H_mat[0, 0].real) * M1 / (8.0 * PI)
    H1 = math.sqrt(PI * PI * gstar / 90.0) * M1 * M1 / MP
    K1 = Gamma_N1 / H1
    m_tilde_1_eV = float(H_mat[0, 0].real) * (V_EW ** 2) / (2.0 * M1) * 1e9

    # Buchmuller-Di Bari-Plumacher Boltzmann ODEs for (Y_{N1}(z), Y_{B-L}(z))
    Y_N1_0 = 45.0 / (2.0 * PI ** 4 * gstar)  # 2 spin states of Majorana N_1 (Maxwell-Boltzmann)
    Y_L_eq = Y_N1_0  # 1 lepton doublet (2 components = 2 dof)

    def Y_N1_eq(z: float) -> float:
        return Y_N1_0 * 0.5 * z * z * float(kn(2, z))

    def rhs(z: float, y: np.ndarray) -> list[float]:
        YN, YBL = float(y[0]), float(y[1])
        yeq = Y_N1_eq(z)
        k1k2 = float(kn(1, z) / kn(2, z)) if z < 50.0 else 1.0
        D = K1 * z * k1k2
        # Inverse-decay washout W_ID = (1/2) D (Y_N1^eq / Y_L^eq)
        W_ID = 0.5 * D * (yeq / Y_L_eq)
        # Delta L = 2 off-shell washout: W_{Delta L=2} ~ (12 / pi^2) * (M_1 M_P / (1.66 sqrt(g*) v^4)) * m_bar^2 / z^2
        # Standard BDP coefficient: W_{dL=2}(z) = (18 sqrt(10) / (pi^4 sqrt(g*))) * (M_P M_1 / v^4) * sum(m_i^2) / z^2
        sum_m2 = m1 * m1 + m2 * m2 + m3 * m3
        W_dL2 = (0.186 * (106.75 / gstar) ** 0.5) * (M1 * MP / (V_EW ** 4)) * sum_m2 / (z * z)
        dYN = -D * (YN - yeq)
        dYBL = -eps_N1 * D * (YN - yeq) - (W_ID + W_dL2) * YBL
        return [dYN, dYBL]

    sol = solve_ivp(rhs, (0.1, 40.0), [0.0, 0.0], method="Radau", rtol=rtol, atol=1e-18, dense_output=True)
    if not sol.success:
        raise RuntimeError(f"Thermal leptogenesis ODE failed: {sol.message}")

    YBL_fin = float(sol.y[1, -1])
    Y_B = C_SPHAL * YBL_fin
    eta_B = S0_OVER_NGAMMA0 * Y_B
    tr_ynu_sq = float(np.trace(H_mat).real)

    return {
        "M_R_GeV": list(M_R),
        "M_sigma_GeV": 3.0e11,
        "gstar_at_M1": gstar,
        "light_neutrino_masses_eV": [m1 * 1e9, m2 * 1e9, m3 * 1e9],
        "sum_m_nu_eV": (m1 + m2 + m3) * 1e9,
        "m_beta_beta_range_eV": [min(mbb_vals), max(mbb_vals)],
        "casas_ibarra_z12_im": z12_im,
        "casas_ibarra_z13_re": z13_re,
        "casas_ibarra_z13_im": z13_im,
        "seesaw_matrix_rel_err": seesaw_err,
        "Tr_Ynu_dag_Ynu": tr_ynu_sq,
        "m_tilde_1_eV": m_tilde_1_eV,
        "K_1": K1,
        "eps_N1": eps_N1,
        "Y_BminusL_final": YBL_fin,
        "Y_B_final": Y_B,
        "eta_B": eta_B,
        "Delta_Neff_contribution": 0.0,
        "passes_N2_leptogenesis_criteria": bool(
            ETA_B_MIN <= eta_B <= ETA_B_MAX and seesaw_err < 1e-13 and tr_ynu_sq < 4.0 * PI
        ),
        "_sol": sol,
        "_Y_N1_eq": Y_N1_eq,
    }


def run_option_n2() -> tuple[dict[str, Any], dict[str, Any]]:
    """Run Option N2: exact operator enumeration + Type-I seesaw thermal leptogenesis."""
    op_enum = enumerate_flavon_operators()
    # Hierarchical right-handed Majorana masses above Davidson-Ibarra floor at g_* = 171.75
    M_R = (2.0e11, 8.0e11, 3.0e12)
    m_lightest = 0.002

    # Solve exact Casas-Ibarra imaginary angle z13_im in (-0.5, 0.0) to hit Planck eta_B = 6.12e-10
    def _eta_res(z13im: float) -> float:
        r = integrate_thermal_leptogenesis_n2(M_R, m_lightest, z12_im=0.10, z13_re=0.50, z13_im=z13im)
        return r["eta_B"] - ETA_B_TARGET

    grid = np.linspace(-0.35, -0.01, 35)
    vals = [_eta_res(float(g)) for g in grid]
    bracket = None
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            bracket = (float(grid[i]), float(grid[i + 1]))
            break
    assert bracket is not None, "Could not bracket eta_B target in Casas-Ibarra scan"
    z13im_star = float(brentq(_eta_res, bracket[0], bracket[1], xtol=1e-12))

    bench = integrate_thermal_leptogenesis_n2(M_R, m_lightest, z12_im=0.10, z13_re=0.50, z13_im=z13im_star, rtol=1e-12)
    bench_std = integrate_thermal_leptogenesis_n2(M_R, m_lightest, z12_im=0.10, z13_re=0.50, z13_im=z13im_star, rtol=1e-10)
    ode_rel_diff = abs(bench["eta_B"] / bench_std["eta_B"] - 1.0)
    sol = bench.pop("_sol")
    y_eq = bench.pop("_Y_N1_eq")
    bench["ode_rtol_1e10_vs_1e12_rel_diff"] = ode_rel_diff

    r1 = op_enum["regime_1_INV1_full_U1BL_x_Z3lep"]
    passes_all = bool(
        bench["passes_N2_leptogenesis_criteria"]
        and r1["dim4_majorana_yukawa_allowed"]
        and r1["dim5_weinberg_postvev_allowed"]
        and r1["count_dB_nonzero_dim_le_9"] == 0
        and r1["count_dB1_dim6_proton_decay"] == 0
        and r1["count_dB2_dim9_nnbar_oscillation"] == 0
    )
    return {
        "operator_enumeration": op_enum,
        "thermal_leptogenesis_benchmark": bench,
        "passes_N2_all_criteria": passes_all,
    }, {"sol": sol, "Y_N1_eq": y_eq}


def run_pillar_c2(g2_M1: float = 0.562, gY_M1: float = 0.434) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run both Option N1 and Option N2 of Pillar C2."""
    n1_res, n1_traj = run_option_n1(g2_M1, gY_M1)
    n2_res, n2_traj = run_option_n2()
    summary = {
        "option_N1_unbroken_Z3lep_dirac": n1_res,
        "option_N2_broken_Z3lep_flavon_seesaw": n2_res,
        "experimental_fork_comparison": {
            "N1_m_beta_beta_eV": 0.0,
            "N2_m_beta_beta_range_eV": n2_res["thermal_leptogenesis_benchmark"]["m_beta_beta_range_eV"],
            "N1_Delta_Neff": n1_res["benchmark"]["Delta_Neff_integrated"],
            "N2_Delta_Neff": 0.0,
            "N1_proton_decay_dim6": "Forbidden identically by unbroken Z_3^lep x U(1)_{B-L}",
            "N2_proton_decay_dim6": (
                "Forbidden identically by residual Z_3^B x Z_2^{B-L} when UV holds INV-1's full U(1)_{B-L} x Z_3^lep; "
                "ONLY first Delta B=3 at dim-15/16. Contrast: Z_3^lep-only UV collapses via dim-7 sig*QQQL."
            ),
        },
        "both_options_resolved": bool(
            n1_res["benchmark"]["passes_N1_criteria"] and n2_res["passes_N2_all_criteria"]
        ),
    }
    return summary, {"n1": n1_traj, "n2": n2_traj}


if __name__ == "__main__":
    res, _ = run_pillar_c2()
    b1 = res["option_N1_unbroken_Z3lep_dirac"]["benchmark"]
    print("=== Option N1 (Dirac Leptogenesis) ===")
    print(f"  sin_delta={b1['sin_delta']:.5f} K={b1['K_decay']:.2f} B_nu={b1['B_nu']:.5f} eps_nu={b1['eps_nu']:.3e}")
    print(f"  eta_B={b1['eta_B']:.5e} dNeff={b1['Delta_Neff_integrated']:.5f} (cap={b1['Delta_Neff_full_thermal_cap_g171']:.5f}) GammaLR/H={b1['Gamma_LR_over_H_at_TEW']:.2e} PASS={b1['passes_N1_criteria']}")
    b2 = res["option_N2_broken_Z3lep_flavon_seesaw"]["thermal_leptogenesis_benchmark"]
    op = res["option_N2_broken_Z3lep_flavon_seesaw"]["operator_enumeration"]
    print("=== Option N2 (Flavon Delta L=2 + Seesaw) ===")
    print(f"  Enumerated gauge-inv ops dim 4..9: {op['total_gauge_invariant_ops_enumerated_dim4_to_9']}")
    print(f"  INV-1 full dB!=0 dim<=9: {op['regime_1_INV1_full_U1BL_x_Z3lep']['count_dB_nonzero_dim_le_9']}, dim5 Weinberg: {op['regime_1_INV1_full_U1BL_x_Z3lep']['dim5_weinberg_postvev_allowed']}")
    print(f"  Z3-only dim7->6 proton collapse count: {op['regime_2_Z3lep_only_no_U1BL']['count_dim7_collapsing_to_eff_dim6_proton']}")
    print(f"  Tr(Y_nu^dag Y_nu)={b2['Tr_Ynu_dag_Ynu']:.5f} K1={b2['K_1']:.2f} eps_N1={b2['eps_N1']:.3e} eta_B={b2['eta_B']:.5e} m_bb={b2['m_beta_beta_range_eV']} PASS={res['option_N2_broken_Z3lep_flavon_seesaw']['passes_N2_all_criteria']}")
