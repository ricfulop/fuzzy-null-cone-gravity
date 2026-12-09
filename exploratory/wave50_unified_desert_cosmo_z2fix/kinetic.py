"""Run the inherited kinetic approximation with live thresholds."""
import math

from flow import active_state
from model import P, digest
import boltzmann

TARGET = 6.12e-10


def run(flow, wall):
    phi1 = active_state(flow, P["M_Phi1"])
    phi2 = active_state(flow, P["M_Phi2"])
    # Phi2 is integrated out below its threshold. Use its matching-scale
    # vertex in the inherited interference term. Running of that operator in
    # the intervening EFT is absent from this diagnostic.
    source = {
        "g2": phi1["g2"], "g_y": math.sqrt(3 / 5) * phi1["g1"],
        "y_nu1": phi1["ynp1"], "y_u1": phi1["yup1"],
        "y_nu2": phi2["ynp2"], "y_u2": phi2["yup2"],
        "m1": P["M_Phi1"], "m2": P["M_Phi2"], "gstar": wall["gstar_reheat_proxy"],
    }

    def solve(z_initial, initial_doublet_fraction):
        kwargs = source | {"z_initial": z_initial, "initial_doublet_fraction": initial_doublet_fraction,
                           "rtol": 2e-11}
        slope = boltzmann.solve(**kwargs, method="LSODA")["eta_B"]
        required = TARGET / slope
        # Compute the largest physically reachable yield for an out-of-range fit.
        phase = max(-1, min(required, 1))
        outcomes = {method: boltzmann.solve(**kwargs, sin_delta=phase, method=method)
                    for method in ("Radau", "LSODA")}
        for val in outcomes.values():
            val["Delta_N_eff"] = val.pop("delta_neff")
        return {
            **outcomes, "sin_delta": phase, "sin_delta_required": required, "z_initial": z_initial,
            "initial_doublet_fraction": initial_doublet_fraction,
            "max_eta_B_at_abs_sin_delta_1": abs(slope),
        }

    z_reheat = P["M_Phi1"] / wall["T_reh"]
    equilibrium = solve(z_reheat, 1.0)
    return {
        **equilibrium,
        "warm_thermal_reference": solve(0.1, 1.0),
        "instantaneous_reheat_empty_Phi1": solve(z_reheat, 0.0),
        "phi1_state_sha256": digest(phi1), "phi1_state": phi1, "phi2_state": phi2,
        "network_inputs": source,
        "symmetry": f"Z{3}_lep",
        "majorana_operator_charge_mod3": (2 * P["Z3_lepton_charge"]) % 3,
        "m_beta_beta": 0 if (2 * P["Z3_lepton_charge"]) % 3 else None,
        "scope": "one-flavor MB diagnostic; instant radiation history; no Phi2 EFT running",
    }
