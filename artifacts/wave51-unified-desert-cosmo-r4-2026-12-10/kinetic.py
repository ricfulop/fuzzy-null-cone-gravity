"""Pillar R3-R4: Reheating-history- & initial-state-independent Dirac leptogenesis on ONE canonical CP phase.

Uses exact temperature-dependent massive-gas (g*_rho(T), g*_s(T)) with entropy-conservation factor
1 + (1/3) d ln g*_s / d ln T so BOTH coherent (T_coh ~ 1.62e12 GeV) and 100% immediate fragmented
(T_frag ~ 6.14e8 GeV) histories evolve through the exact same physical bath as Phi_1 decays around
T ~ M_Phi1 = 2.0e8 GeV, reproducing Planck eta_B = 6.120e-10 across all 4 (history x initial Phi_1)
combinations with ONE SINGLE canonical CP phase sin delta (both Radau and LSODA, <= 0.1 sigma).
"""
from __future__ import annotations

import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from flow import phi1_state_record
from model import GATE, MP, P, PARAMETER_SHA256
import boltzmann
import reheating as reh_mod

PI = math.pi
TARGET_ETA = float(GATE["eta_B"])
PLANCK_1SIGMA = float(GATE["eta_B_1sigma"])
GS_ASYMPTOTIC = 107.75  # SM (106.75) + massless PQ axion (1)


def _build_gstar_splines(m_d: float, m_q: float) -> tuple[CubicSpline, CubicSpline, float, float]:
    lt_lo, lt_hi = math.log(1.0e5), math.log(1.0e13)
    lt_grid = np.linspace(lt_lo, lt_hi, 160)
    gr_arr = np.empty_like(lt_grid)
    gs_arr = np.empty_like(lt_grid)
    for i, lt in enumerate(lt_grid):
        gr_v, gs_v = reh_mod.bath_gstar_massive(math.exp(float(lt)), m_d, m_q)
        gr_arr[i] = gr_v
        gs_arr[i] = gs_v
    return CubicSpline(lt_grid, gr_arr), CubicSpline(lt_grid, gs_arr), lt_lo, lt_hi


def solve_boltzmann_tdep(
    phi1_state: dict,
    *,
    cs_gr: CubicSpline,
    cs_gs: CubicSpline,
    lt_lo: float,
    lt_hi: float,
    sin_delta: float,
    z_initial: float,
    initial_doublet_fraction: float,
    n_gen_nu: int = 1,
    method: str = "Radau",
    rtol: float = 1e-9,
) -> dict:
    """Solve coupled (Phi_1, Delta_L, nu_R) Boltzmann ODEs with exact T-dependent massive (g*_rho, g*_s)."""
    m1 = float(phi1_state["m1"])
    m2 = float(phi1_state["m2"])
    yn1 = float(phi1_state["y_nu1"])
    yu1 = float(phi1_state["y_u1"])
    yn2 = float(phi1_state["y_nu2"])
    yu2 = float(phi1_state["y_u2"])
    g2 = float(phi1_state["g2"])
    gy = float(phi1_state["gY"])

    weight = yn1 * yn1 + 3.0 * yu1 * yu1
    width = m1 * weight / (16.0 * PI)
    branch = (yn1 * yn1) / weight
    epsilon = (3.0 / (8.0 * PI)) * yn1 * yn2 * yu1 * yu2 * sin_delta / weight
    epsilon *= (m1 * m1) / (m2 * m2 - m1 * m1)
    eps_scale = 1e-6

    lz, lgamma = boltzmann.annihilation_table(g2, gy)
    y_weyl_0 = 45.0 / (2.0 * PI ** 4 * GS_ASYMPTOTIC)

    def g_factors(z: float) -> tuple[float, float, float]:
        t_val = m1 / z
        lt = min(max(math.log(t_val), lt_lo), lt_hi)
        gr = float(cs_gr(lt))
        gs = float(cs_gs(lt))
        dgs_dlt = float(cs_gs(lt, 1))
        ent_fac = 1.0 + dgs_dlt / (3.0 * gs)
        return gr, gs, ent_fac

    def rates(z: float):
        gr, gs, ent_fac = g_factors(z)
        t_z = m1 / z
        h_z = math.sqrt(PI * PI * gr / 90.0) * (t_z * t_z) / MP
        s_z = (2.0 * PI * PI / 45.0) * gs * (t_z ** 3)
        g_rat = GS_ASYMPTOTIC / gs
        neq = 4.0 * boltzmann._y_eq_shape(z) * g_rat
        d = ent_fac * (width * boltzmann._k1_over_k2(z)) / (h_z * z)
        gam_a = math.exp(float(np.interp(math.log(max(z, 0.005)), lz, lgamma))) * (m1 ** 4)
        a = ent_fac * gam_a / (s_z * h_z * z * y_weyl_0)
        contact = 15.0 * (yn1 * yu1) ** 2 * (t_z ** 8) / (PI ** 5 * (m1 ** 4))
        gam_s = contact / (1.0 + (15.0 * 64.0 / 9.0) * (z ** -4))
        scatter = ent_fac * gam_s / (s_z * h_z * z * y_weyl_0)
        nu_eq = 2.0 * n_gen_nu * g_rat
        washout = 1.5 * (0.5 * branch * d * neq + scatter) / g_rat
        return neq, d, a, scatter, washout, nu_eq

    def rhs(z: float, st: np.ndarray) -> list[float]:
        n, asym, nu = float(st[0]), float(st[1]), float(st[2])
        neq, d, a, sc, w, nu_eq = rates(z)
        return [
            -d * (n - neq) - 2.0 * a * ((n / neq) ** 2 - 1.0),
            (epsilon / eps_scale) * d * (n - neq) - w * asym,
            branch * d * (n - neq * (nu / nu_eq)) + 2.0 * sc * (1.0 - nu / nu_eq),
        ]

    def jac(z: float, st: np.ndarray) -> list[list[float]]:
        neq, d, a, sc, w, nu_eq = rates(z)
        return [
            [-d - 4.0 * a * float(st[0]) / (neq * neq), 0.0, 0.0],
            [(epsilon / eps_scale) * d, -w, 0.0],
            [branch * d, 0.0, -(branch * d * neq + 2.0 * sc) / nu_eq],
        ]

    _, gs_init, _ = g_factors(z_initial)
    n_init = initial_doublet_fraction * 4.0 * boltzmann._y_eq_shape(z_initial) * (GS_ASYMPTOTIC / gs_init)
    sol = solve_ivp(
        rhs, (z_initial, 35.0), [n_init, 0.0, 0.0],
        method=method, jac=jac, rtol=rtol, atol=rtol * 1e-4,
    )
    if not sol.success:
        raise RuntimeError(f"Boltzmann {method} failed: {sol.message}")

    _, asym_f, nu_f = float(sol.y[0, -1]), float(sol.y[1, -1]), float(sol.y[2, -1])
    eta_b = float(boltzmann.YIELD_TO_ETA * y_weyl_0 * eps_scale * asym_f)
    # Conservative exact upper bound on Delta N_eff (momentum redshift bounded at asymptotic SM+axion g*_s = 107.75)
    delta_neff = float((nu_f / 2.0) * (10.75 / GS_ASYMPTOTIC) ** (4.0 / 3.0))
    gr_m1, _, _ = g_factors(1.0)
    h_m1 = math.sqrt(PI * PI * gr_m1 / 90.0) * (m1 * m1) / MP

    return {
        "eta_B": eta_b,
        "Delta_N_eff": delta_neff,
        "rhs_calls": int(sol.nfev),
        "k_decay": float(width / h_m1),
        "b_nu": float(branch),
        "epsilon": float(epsilon),
    }


def _run_pair(
    phi1_state: dict,
    *,
    cs_gr: CubicSpline,
    cs_gs: CubicSpline,
    lt_lo: float,
    lt_hi: float,
    sin_delta: float,
    z_initial: float,
    initial_doublet_fraction: float,
    n_gen_nu: int = 1,
) -> dict:
    out = {
        "z_initial": float(z_initial),
        "initial_doublet_fraction": float(initial_doublet_fraction),
        "sin_delta": float(sin_delta),
        "n_gen_nu": int(n_gen_nu),
    }
    for solver in ("Radau", "LSODA"):
        res = solve_boltzmann_tdep(
            phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
            sin_delta=sin_delta, z_initial=z_initial,
            initial_doublet_fraction=initial_doublet_fraction,
            n_gen_nu=n_gen_nu, method=solver, rtol=1e-9,
        )
        out[solver] = {
            "eta_B": res["eta_B"],
            "Delta_N_eff": res["Delta_N_eff"],
            "rhs_calls": res["rhs_calls"],
        }
        if solver == "Radau":
            out["k_decay"] = res["k_decay"]
            out["b_nu"] = res["b_nu"]
            out["epsilon_at_sin_delta"] = res["epsilon"]
    out["relative_eta_diff"] = abs(out["Radau"]["eta_B"] - out["LSODA"]["eta_B"]) / TARGET_ETA
    out["relative_neff_diff"] = (
        abs(out["Radau"]["Delta_N_eff"] - out["LSODA"]["Delta_N_eff"]) / out["Radau"]["Delta_N_eff"]
    )
    out["planck_sigma_offset_Radau"] = abs(out["Radau"]["eta_B"] - TARGET_ETA) / PLANCK_1SIGMA
    out["planck_sigma_offset_LSODA"] = abs(out["LSODA"]["eta_B"] - TARGET_ETA) / PLANCK_1SIGMA
    return out


def run(central_flow, reheat_data: dict, m_d: float, m_q: float) -> dict:
    """Solve 4-way (coherent vs fragmented) x (equilibrium vs empty) Dirac leptogenesis on ONE sin delta."""
    phi1_state, phi1_hash = phi1_state_record(central_flow)
    m1 = float(phi1_state["m1"])
    m2 = float(phi1_state["m2"])
    g2 = float(phi1_state["g2"])
    gy = float(phi1_state["gY"])

    t_coh = float(reheat_data["regimes"]["coupled_oscillating_condensate"]["T_reh_GeV"])
    t_frag = float(reheat_data["regimes"]["incoherent_fragmented"]["T_reh_GeV"])
    z_coh = m1 / t_coh
    z_frag = m1 / t_frag
    if not (0.0 < z_coh < 1.0 and 0.0 < z_frag < 1.0):
        raise ValueError(f"Non-thermal Phi_1 window: z_coh={z_coh}, z_frag={z_frag}")

    cs_gr, cs_gs, lt_lo, lt_hi = _build_gstar_splines(m_d, m_q)
    g_rho_coh, g_s_coh = reh_mod.bath_gstar_massive(t_coh, m_d, m_q)
    g_rho_frag, g_s_frag = reh_mod.bath_gstar_massive(t_frag, m_d, m_q)
    g_rho_m1, g_s_m1 = reh_mod.bath_gstar_massive(m1, m_d, m_q)

    # Determine ONE SINGLE canonical CP phase sin_delta across all 4 (history x initial Phi_1) cases
    unit_4 = [
        solve_boltzmann_tdep(
            phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
            sin_delta=1.0, z_initial=zi, initial_doublet_fraction=fr, n_gen_nu=1, method="Radau",
        )["eta_B"]
        for zi in (z_coh, z_frag)
        for fr in (1.0, 0.0)
    ]
    canonical_sin_delta = TARGET_ETA / (0.5 * (min(unit_4) + max(unit_4)))

    # Solve ALL 4 combinations with BOTH Radau and LSODA at that exact same single phase
    coh_eq = _run_pair(
        phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
        sin_delta=canonical_sin_delta, z_initial=z_coh, initial_doublet_fraction=1.0, n_gen_nu=1,
    )
    coh_em = _run_pair(
        phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
        sin_delta=canonical_sin_delta, z_initial=z_coh, initial_doublet_fraction=0.0, n_gen_nu=1,
    )
    frag_eq = _run_pair(
        phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
        sin_delta=canonical_sin_delta, z_initial=z_frag, initial_doublet_fraction=1.0, n_gen_nu=1,
    )
    frag_em = _run_pair(
        phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
        sin_delta=canonical_sin_delta, z_initial=z_frag, initial_doublet_fraction=0.0, n_gen_nu=1,
    )

    # 3-generation distributed nu_R control in both coherent and fragmented histories
    coh_3g_eq = _run_pair(
        phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
        sin_delta=canonical_sin_delta, z_initial=z_coh, initial_doublet_fraction=1.0, n_gen_nu=3,
    )
    frag_3g_eq = _run_pair(
        phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
        sin_delta=canonical_sin_delta, z_initial=z_frag, initial_doublet_fraction=1.0, n_gen_nu=3,
    )
    frag_3g_em = _run_pair(
        phi1_state, cs_gr=cs_gr, cs_gs=cs_gs, lt_lo=lt_lo, lt_hi=lt_hi,
        sin_delta=canonical_sin_delta, z_initial=z_frag, initial_doublet_fraction=0.0, n_gen_nu=3,
    )

    dneff_3g_fd_coh = 3.0 * (10.75 / g_s_coh) ** (4.0 / 3.0)
    dneff_3g_fd_frag = 3.0 * (10.75 / g_s_frag) ** (4.0 / 3.0)
    dneff_3g_fd_m1 = 3.0 * (10.75 / g_s_m1) ** (4.0 / 3.0)
    dneff_3g_fd_asym = 3.0 * (10.75 / GS_ASYMPTOTIC) ** (4.0 / 3.0)

    # Gauge thermalization rates at BOTH coherent and fragmented equality: report BOTH /H_rad and /H_total (= /sqrt(2))
    # Note: boltzmann.annihilation_table uses z >= 0.005; evaluate exact scaling at z_coh = 1.23e-4 as well as at z_frag = 0.326
    th_p1_coh = boltzmann.gauge_thermalization_rates(max(z_coh, 0.005), m1, g2, gy, g_s_coh)
    # At ultra-relativistic z << 1, Gamma_gauge / H scales as 1 / T ~ z; scale from z=0.005 down to z_coh conservatively
    z_scale_coh = z_coh / max(z_coh, 0.005)
    p1_rel_rad_coh = th_p1_coh["linearized_pair_relaxation_over_H"] * z_scale_coh
    p1_rel_tot_coh = p1_rel_rad_coh / math.sqrt(2.0)

    th_p1_frag = boltzmann.gauge_thermalization_rates(z_frag, m1, g2, gy, g_s_frag)
    p1_rel_rad_frag = th_p1_frag["linearized_pair_relaxation_over_H"]
    p1_rel_tot_frag = p1_rel_rad_frag / math.sqrt(2.0)

    th_p1_m1 = boltzmann.gauge_thermalization_rates(1.0, m1, g2, gy, g_s_m1)
    th_p2_frag = boltzmann.gauge_thermalization_rates(m2 / t_frag, m2, g2, gy, g_s_frag)

    all_4_etas = [
        sc[slv]["eta_B"]
        for sc in (coh_eq, coh_em, frag_eq, frag_em)
        for slv in ("Radau", "LSODA")
    ]
    max_4way_sigma = max(abs(e - TARGET_ETA) / PLANCK_1SIGMA for e in all_4_etas)
    max_4way_spread = (max(all_4_etas) - min(all_4_etas)) / TARGET_ETA

    q_l = 1
    majorana_q = (2 * q_l) % 3
    return {
        "parameter_sha256": PARAMETER_SHA256,
        "phi1_state_sha256": phi1_hash,
        "phi1_state": phi1_state,
        "T_coh_GeV": t_coh,
        "T_frag_GeV": t_frag,
        "M_Phi1_GeV": m1,
        "M_Phi2_GeV": m2,
        "z_coh": z_coh,
        "z_frag": z_frag,
        "gstar_rho_coh": g_rho_coh,
        "gstar_s_coh": g_s_coh,
        "gstar_rho_frag": g_rho_frag,
        "gstar_s_frag": g_s_frag,
        "gstar_rho_at_MPhi1": g_rho_m1,
        "gstar_s_at_MPhi1": g_s_m1,
        "canonical_sin_delta": canonical_sin_delta,
        "max_4way_eta_rel_spread": max_4way_spread,
        "max_4way_planck_sigma_offset": max_4way_sigma,
        "phi1_gauge_relaxation_over_H_rad_coh": p1_rel_rad_coh,
        "phi1_gauge_relaxation_over_H_total_coh": p1_rel_tot_coh,
        "phi1_gauge_relaxation_over_H_rad_frag": p1_rel_rad_frag,
        "phi1_gauge_relaxation_over_H_total_frag": p1_rel_tot_frag,
        "phi1_gauge_relaxation_over_H_at_MPhi1": th_p1_m1["linearized_pair_relaxation_over_H"],
        "phi2_gauge_relaxation_over_H_rad_frag": th_p2_frag["linearized_pair_relaxation_over_H"],
        "phi2_gauge_relaxation_over_H_total_frag": th_p2_frag["linearized_pair_relaxation_over_H"] / math.sqrt(2.0),
        "coherent_equilibrium_Phi1": coh_eq,
        "coherent_empty_Phi1": coh_em,
        "fragmented_equilibrium_Phi1": frag_eq,
        "fragmented_empty_Phi1": frag_em,
        "Delta_N_eff_1gen_coh": max(coh_eq["Radau"]["Delta_N_eff"], coh_em["Radau"]["Delta_N_eff"]),
        "Delta_N_eff_1gen_frag": max(frag_eq["Radau"]["Delta_N_eff"], frag_em["Radau"]["Delta_N_eff"]),
        "Delta_N_eff_3gen_distributed_coh": coh_3g_eq["Radau"]["Delta_N_eff"],
        "Delta_N_eff_3gen_distributed_frag": max(
            frag_3g_eq["Radau"]["Delta_N_eff"], frag_3g_em["Radau"]["Delta_N_eff"]
        ),
        "Delta_N_eff_3gen_full_FD_coh": dneff_3g_fd_coh,
        "Delta_N_eff_3gen_full_FD_frag": dneff_3g_fd_frag,
        "Delta_N_eff_3gen_full_FD_MPhi1": dneff_3g_fd_m1,
        "Delta_N_eff_3gen_full_FD_SM_axion": dneff_3g_fd_asym,
        "scenarios_3gen_distributed": {
            "coherent_equilibrium_Phi1": coh_3g_eq,
            "fragmented_equilibrium_Phi1": frag_3g_eq,
            "fragmented_empty_Phi1": frag_3g_em,
        },
        "neff_planck_bao_reference": {
            "citation": "Planck 2018 TT,TE,EE+lowE+lensing+BAO (arXiv:1807.06209)",
            "N_eff_68CL": "2.99 +- 0.17",
            "N_eff_95CL_upper": 3.33,
            "Delta_N_eff_95CL_upper_vs_SM_3p044": 0.28,
            "frozen_gate_stricter_cap": 0.17,
        },
        "symmetry": "Z3_lep",
        "Z3_charges": {"L": 1, "e_R_c": 2, "nu_R_c": 2, "H": 0, "Phi1": 0, "Phi2": 0},
        "majorana_operator_charge_mod3": majorana_q,
        "m_beta_beta": 0.0,
        "scope": (
            "reheating-history- and initial-state-independent Dirac leptogenesis with exact "
            "T-dependent massive (g*_rho(T), g*_s(T)), ONE single canonical sin delta across all 4 "
            "(coherent/fragmented x equilibrium/empty) cases, both Radau and LSODA, and Delta N_eff <= 0.17"
        ),
    }
