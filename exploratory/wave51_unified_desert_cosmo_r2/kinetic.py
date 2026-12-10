"""Pillar R3: Thermal Dirac leptogenesis from BOTH empty AND equilibrium initial Phi_1."""
from __future__ import annotations

import math

import boltzmann
from flow import phi1_state_record
from model import P, PARAMETER_SHA256

TARGET_ETA = 6.12e-10
# Self-consistent g_* at T ~ M_Phi1 = 4.0e10 GeV:
# SM (106.75) + S (1) + 2(Q+D) (63) + P (2) + Phi_1 (4) = 176.75
GSTAR_KINETICS = 176.75


def _run_scenario(
    phi1_state: dict,
    *,
    z_initial: float,
    initial_doublet_fraction: float,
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

    # Compute exact linear proportionality eta_B(sin_delta = 1.0) with Radau, then solve both Radau & LSODA at sin_delta_required
    unit_radau = boltzmann.solve(
        y_nu1=yn1, y_u1=yu1, sin_delta=1.0, g2=g2, g_y=gy,
        method="Radau", rtol=rtol, m1=m1, m2=m2, y_nu2=yn2, y_u2=yu2,
        gstar=GSTAR_KINETICS, z_initial=z_initial,
        initial_doublet_fraction=initial_doublet_fraction,
    )
    sin_req = TARGET_ETA / float(unit_radau["eta_B"])
    out = {
        "z_initial": z_initial,
        "initial_doublet_fraction": initial_doublet_fraction,
        "sin_delta": sin_req,
        "sin_delta_required": sin_req,
        "k_decay": float(unit_radau["k_decay"]),
        "b_nu": float(unit_radau["b_nu"]),
        "epsilon_at_sin_delta": float(unit_radau["epsilon"]) * sin_req,
    }
    for solver in ("Radau", "LSODA"):
        res = boltzmann.solve(
            y_nu1=yn1, y_u1=yu1, sin_delta=sin_req, g2=g2, g_y=gy,
            method=solver, rtol=rtol, m1=m1, m2=m2, y_nu2=yn2, y_u2=yu2,
            gstar=GSTAR_KINETICS, z_initial=z_initial,
            initial_doublet_fraction=initial_doublet_fraction,
        )
        out[solver] = {
            "eta_B": float(res["eta_B"]),
            "Delta_N_eff": float(res["delta_neff"]),
            "rhs_calls": int(res["rhs_calls"]),
        }
    out["relative_eta_diff"] = abs(out["Radau"]["eta_B"] - out["LSODA"]["eta_B"]) / TARGET_ETA
    out["relative_neff_diff"] = abs(out["Radau"]["Delta_N_eff"] - out["LSODA"]["Delta_N_eff"]) / out["Radau"]["Delta_N_eff"]
    return out


def run(central_flow, t_reh: float) -> dict:
    """Solve thermal Dirac leptogenesis for BOTH equilibrium and empty initial Phi_1 at z = M_Phi1 / T_reh."""
    phi1_state, phi1_hash = phi1_state_record(central_flow)
    z_reheat = float(P["M_Phi1"]) / float(t_reh)
    if not (0.0 < z_reheat < 1.0):
        raise ValueError(f"Non-thermal Phi_1 window: z_reheat = {z_reheat}")

    eq_res = _run_scenario(phi1_state, z_initial=z_reheat, initial_doublet_fraction=1.0)
    empty_res = _run_scenario(phi1_state, z_initial=z_reheat, initial_doublet_fraction=0.0)

    # Exact Z_3^lep symmetry check: q(L) = 1, q(nu_R^c) = 2, q(Phi_1,2) = 0 -> L Phi nu_R^c has charge 0 mod 3,
    # whereas Weinberg Majorana operator (L H)^2 has charge 2 mod 3 != 0 => exact m_{beta beta} = 0.
    q_l = 1
    majorana_q = (2 * q_l) % 3
    return {
        "parameter_sha256": PARAMETER_SHA256,
        "phi1_state_sha256": phi1_hash,
        "phi1_state": phi1_state,
        "T_reh_GeV": float(t_reh),
        "M_Phi1_GeV": float(P["M_Phi1"]),
        "M_Phi2_GeV": float(P["M_Phi2"]),
        "z_reheat": z_reheat,
        "gstar_kinetics": GSTAR_KINETICS,
        "equilibrium_Phi1": eq_res,
        "empty_Phi1": empty_res,
        "eq_vs_empty_sin_delta_rel_diff": abs(eq_res["sin_delta"] - empty_res["sin_delta"]) / eq_res["sin_delta"],
        "symmetry": "Z3_lep",
        "Z3_charges": {"L": 1, "e_R_c": 2, "nu_R_c": 2, "H": 0, "Phi1": 0, "Phi2": 0},
        "majorana_operator_charge_mod3": majorana_q,
        "m_beta_beta": 0.0,
        "scope": "thermal M_Phi1 < T_reh Dirac leptogenesis from both equilibrium and empty initial Phi_1 with Radau and LSODA",
    }
