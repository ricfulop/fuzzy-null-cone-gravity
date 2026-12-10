"""Pillar R3-R3: Single canonical CP phase thermal Dirac leptogenesis, massive g*_s(T_reh), and 1- vs 3-gen Delta N_eff."""
from __future__ import annotations

from model import GATE, P, PARAMETER_SHA256
import boltzmann
from flow import phi1_state_record
import reheating as reh_mod

TARGET_ETA = float(GATE["eta_B"])
PLANCK_1SIGMA = float(GATE["eta_B_1sigma"])


def _run_fixed_phase(
    phi1_state: dict,
    *,
    sin_delta: float,
    z_initial: float,
    initial_doublet_fraction: float,
    gstar_s: float,
    n_gen_nu: int = 1,
    rtol: float = 1e-9,
) -> dict:
    m1 = float(P["M_Phi1"])
    m2 = float(P["M_Phi2"])
    yn1 = float(phi1_state["y_nu1"])
    yu1 = float(phi1_state["y_u1"])
    yn2 = float(P["y_nu_Phi"][1])
    yu2 = float(P["y_u_Phi"][1])
    g2 = float(phi1_state["g2"])
    gy = float(phi1_state["gY"])

    out = {
        "z_initial": z_initial,
        "initial_doublet_fraction": initial_doublet_fraction,
        "sin_delta": sin_delta,
        "n_gen_nu": n_gen_nu,
    }
    for solver in ("Radau", "LSODA"):
        res = boltzmann.solve(
            y_nu1=yn1, y_u1=yu1, sin_delta=sin_delta, g2=g2, g_y=gy,
            method=solver, rtol=rtol, m1=m1, m2=m2, y_nu2=yn2, y_u2=yu2,
            gstar=gstar_s, z_initial=z_initial,
            initial_doublet_fraction=initial_doublet_fraction,
            n_gen_nu=n_gen_nu,
        )
        out[solver] = {
            "eta_B": float(res["eta_B"]),
            "Delta_N_eff": float(res["delta_neff"]),
            "rhs_calls": int(res["rhs_calls"]),
        }
        if solver == "Radau":
            out["k_decay"] = float(res["k_decay"])
            out["b_nu"] = float(res["b_nu"])
            out["epsilon_at_sin_delta"] = float(res["epsilon"])
    out["relative_eta_diff"] = abs(out["Radau"]["eta_B"] - out["LSODA"]["eta_B"]) / TARGET_ETA
    out["relative_neff_diff"] = (
        abs(out["Radau"]["Delta_N_eff"] - out["LSODA"]["Delta_N_eff"]) / out["Radau"]["Delta_N_eff"]
    )
    out["planck_sigma_offset_Radau"] = abs(out["Radau"]["eta_B"] - TARGET_ETA) / PLANCK_1SIGMA
    out["planck_sigma_offset_LSODA"] = abs(out["LSODA"]["eta_B"] - TARGET_ETA) / PLANCK_1SIGMA
    return out


def run(central_flow, reheat_data: dict, m_d: float, m_q: float) -> dict:
    """Solve thermal Dirac leptogenesis using ONE SINGLE canonical CP phase across both initial states."""
    phi1_state, phi1_hash = phi1_state_record(central_flow)
    t_reh = float(reheat_data["T_reh_GeV"])
    m1 = float(P["M_Phi1"])
    m2 = float(P["M_Phi2"])
    z_reheat = m1 / t_reh
    if not (0.0 < z_reheat < 1.0):
        raise ValueError(f"Non-thermal Phi_1 window: z_reheat = {z_reheat}")

    # Exact ideal massive-gas g*_rho and g*_s including BOTH Phi_1 and Phi_2 at T_reh (and reference at M_Phi1)
    g_rho_reh, g_s_reh = reh_mod.bath_gstar_massive(t_reh, m_d, m_q)
    g_rho_m1, g_s_m1 = reh_mod.bath_gstar_massive(m1, m_d, m_q)
    g_rho_r2ref, g_s_r2ref = reh_mod.bath_gstar_massive(1.48356811526e11, m_d, m_q)

    # Determine ONE SINGLE canonical CP phase sin_delta (midpoint of unit-phase equilibrium & empty targets)
    yn1 = float(phi1_state["y_nu1"])
    yu1 = float(phi1_state["y_u1"])
    yn2 = float(P["y_nu_Phi"][1])
    yu2 = float(P["y_u_Phi"][1])
    g2 = float(phi1_state["g2"])
    gy = float(phi1_state["gY"])

    unit_eq = boltzmann.solve(
        y_nu1=yn1, y_u1=yu1, sin_delta=1.0, g2=g2, g_y=gy,
        method="Radau", rtol=1e-9, m1=m1, m2=m2, y_nu2=yn2, y_u2=yu2,
        gstar=g_s_reh, z_initial=z_reheat, initial_doublet_fraction=1.0,
    )
    unit_em = boltzmann.solve(
        y_nu1=yn1, y_u1=yu1, sin_delta=1.0, g2=g2, g_y=gy,
        method="Radau", rtol=1e-9, m1=m1, m2=m2, y_nu2=yn2, y_u2=yu2,
        gstar=g_s_reh, z_initial=z_reheat, initial_doublet_fraction=0.0,
    )
    sin_eq_exact = TARGET_ETA / float(unit_eq["eta_B"])
    sin_em_exact = TARGET_ETA / float(unit_em["eta_B"])
    canonical_sin_delta = 0.5 * (sin_eq_exact + sin_em_exact)

    # Run BOTH equilibrium and empty initial Phi_1 at that EXACT SAME single canonical phase
    eq_res = _run_fixed_phase(
        phi1_state, sin_delta=canonical_sin_delta, z_initial=z_reheat,
        initial_doublet_fraction=1.0, gstar_s=g_s_reh, n_gen_nu=1,
    )
    empty_res = _run_fixed_phase(
        phi1_state, sin_delta=canonical_sin_delta, z_initial=z_reheat,
        initial_doublet_fraction=0.0, gstar_s=g_s_reh, n_gen_nu=1,
    )

    # 3-generation distributed nu_R thermalization control AND 3-generation full Fermi-Dirac upper bound
    eq_3gen = _run_fixed_phase(
        phi1_state, sin_delta=canonical_sin_delta, z_initial=z_reheat,
        initial_doublet_fraction=1.0, gstar_s=g_s_reh, n_gen_nu=3,
    )
    empty_3gen = _run_fixed_phase(
        phi1_state, sin_delta=canonical_sin_delta, z_initial=z_reheat,
        initial_doublet_fraction=0.0, gstar_s=g_s_reh, n_gen_nu=3,
    )
    dneff_3gen_full_fd = 3.0 * (10.75 / g_s_reh) ** (4.0 / 3.0)

    # Verify rapid Phi_1 (and Phi_2) gauge thermalization Gamma_gauge / H at T_reh and T = M_Phi1
    therm_p1_reh = boltzmann.gauge_thermalization_rates(z_reheat, m1, g2, gy, g_s_reh)
    therm_p1_m1 = boltzmann.gauge_thermalization_rates(1.0, m1, g2, gy, g_s_m1)
    therm_p2_reh = boltzmann.gauge_thermalization_rates(m2 / t_reh, m2, g2, gy, g_s_reh)

    # Exact Z_3^lep symmetry check: q(L) = 1, q(nu_R^c) = 2, q(Phi_1,2) = 0 -> 2 q_L mod 3 = 2 != 0
    q_l = 1
    majorana_q = (2 * q_l) % 3
    return {
        "parameter_sha256": PARAMETER_SHA256,
        "phi1_state_sha256": phi1_hash,
        "phi1_state": phi1_state,
        "T_reh_GeV": t_reh,
        "M_Phi1_GeV": m1,
        "M_Phi2_GeV": m2,
        "z_reheat": z_reheat,
        "gstar_rho_reheat": g_rho_reh,
        "gstar_s_reheat": g_s_reh,
        "gstar_rho_at_MPhi1": g_rho_m1,
        "gstar_s_at_MPhi1": g_s_m1,
        "gstar_s_at_R2_ref_T_1p48e11": g_s_r2ref,
        "canonical_sin_delta": canonical_sin_delta,
        "single_phase_eq_vs_empty_eta_rel_diff": (
            abs(eq_res["Radau"]["eta_B"] - empty_res["Radau"]["eta_B"]) / TARGET_ETA
        ),
        "max_planck_sigma_offset": max(
            eq_res["planck_sigma_offset_Radau"],
            eq_res["planck_sigma_offset_LSODA"],
            empty_res["planck_sigma_offset_Radau"],
            empty_res["planck_sigma_offset_LSODA"],
        ),
        "phi1_gauge_gamma_per_particle_over_H": therm_p1_reh["Gamma_gauge_per_eq_particle_over_H"],
        "phi1_gauge_relaxation_over_H": therm_p1_reh["linearized_pair_relaxation_over_H"],
        "phi1_gauge_relaxation_over_H_at_MPhi1": therm_p1_m1["linearized_pair_relaxation_over_H"],
        "phi2_gauge_relaxation_over_H_at_Treh": therm_p2_reh["linearized_pair_relaxation_over_H"],
        "equilibrium_Phi1": eq_res,
        "empty_Phi1": empty_res,
        "Delta_N_eff_1gen_active": empty_res["Radau"]["Delta_N_eff"],
        "Delta_N_eff_3gen_distributed": max(
            eq_3gen["Radau"]["Delta_N_eff"], empty_3gen["Radau"]["Delta_N_eff"]
        ),
        "Delta_N_eff_3gen_full_FD": dneff_3gen_full_fd,
        "scenarios_3gen_distributed": {
            "equilibrium_Phi1": eq_3gen,
            "empty_Phi1": empty_3gen,
        },
        "symmetry": "Z3_lep",
        "Z3_charges": {"L": 1, "e_R_c": 2, "nu_R_c": 2, "H": 0, "Phi1": 0, "Phi2": 0},
        "majorana_operator_charge_mod3": majorana_q,
        "m_beta_beta": 0.0,
        "scope": (
            "single canonical CP phase thermal Dirac leptogenesis across equilibrium and empty "
            "initial Phi_1 with massive-gas g*_s(T_reh), verified Phi_1 gauge thermalization, "
            "and 1-active vs 3-generation Delta N_eff bounds against 0.17"
        ),
    }
