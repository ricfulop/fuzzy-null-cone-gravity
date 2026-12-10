"""Build the unified evidence and canonical parameter card from the same flow."""
import json
import math

import cosmology
import decay
import eft
from flow import solve
import kinetic
from model import HERE, HIGGS_JUMP, LHS, MP, P, digest, rge, spectrum
from verdict import GATE, reduce

RESULTS = HERE / "results"


def write(name, obj):
    (RESULTS / name).write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def load(name):
    return json.loads((RESULTS / name).read_text())


def parameter_card(evidence):
    running, cosmo, kinetics, matching = [evidence[key] for key in ("rge", "cosmology", "kinetics", "eft")]
    verdict = reduce(evidence)
    central = running["central"]
    proton_floor_years = 2.4e34
    proton_proxy_years = proton_floor_years * (central["M_U"] / central["proton_proxy_floor_GeV"]) ** 4
    return {
        "schema": GATE["schema"], "model": P["model"], "neutrino_type": "pure Dirac",
        "verdict": verdict["verdict"], "parameter_sha256": evidence["parameter_sha256"],
        "units": {"m_a": "microeV", "m_beta_beta": "eV", "tau_p_bound": "year",
                  "masses_and_mu": "GeV"},
        "M_Z": rge.MZ, "m_t": rge.TOP, "alpha_s(M_Z)": rge.ALPHAS, "m_h": rge.HIGGS,
        **{k: P[k] for k in ("M_S", "lambda_S", "mu_3", "mu_HS", "xi_H", "xi_S",
                             "f_a", "y_mix", "M_Phi1", "M_Phi2")},
        "lambda_HS": LHS, "delta_lambda_H_tree": HIGGS_JUMP,
        "E/N": running["E_over_N"], "N_DW": running["N_DW"], "PQ": running["PQ"],
        "M_2QD": central["M_2QD"], "M_U": central["M_U"], "alpha_U": central["alpha_U"],
        "W": running["W"], "g*_UV": running["gstar_UV"], "Str_M0_UV": running["supertrace_UV"],
        "Lambda_sp": running["Lambda_sp"], "Lambda_uni": cosmo["inflation"]["Lambda_uni"],
        "m_beta_beta": kinetics["m_beta_beta"], "eta_B": kinetics["Radau"]["eta_B"],
        "Delta N_eff": kinetics["Radau"]["Delta_N_eff"], "m_a": cosmo["axion"]["m_a_microeV"],
        "n_s": cosmo["inflation"]["ns"], "r": cosmo["inflation"]["r"],
        "A_s": cosmo["inflation"]["As"], "beta_iso": cosmo["inflation"]["beta_iso"],
        "tau_p_bound": proton_floor_years, "tau_p_conditional_gauge_boson_proxy": proton_proxy_years,
        "Wilson_coefficients": {
            channel: ({"status": "amplitude_derived_gate_normalization_open", **matching["g_3_on_shell"]}
                      if channel == "g_3" else matching["matching"][channel])
            for channel in GATE["wilson_channels"]
        },
        "strict_gate_conventions": {"c_hh": matching["c_hh"], "c_R2": matching["c_R2"]},
        "provenance": {
            "rge": "mixed order; coupled two-loop coverage incomplete",
            "inflation": cosmo["inflation"]["scope"],
            "eta_B_and_Delta_N_eff": "equilibrium Phi1 initial condition at instantaneous reheating; see controls",
            "tau_p": "comparison bound and inherited dimension-six gauge-boson proxy; no UV mediator prediction",
            "wilson": matching["scope"],
        },
    }


def run():
    row, flow = solve()
    print("unified central solution", flush=True)
    wall = cosmology.wall_result()
    print("finite-reheat kinetic checks", flush=True)
    kin = kinetic.run(flow, wall)
    print("two-field modes", flush=True)
    inflation = cosmology.inflation_result(flow)
    print("axion angular average and scale scan", flush=True)
    axion = cosmology.axion_result()
    # A high inflationary fluctuation scale is a diagnostic for the initial
    # phase. Thermal restoration is a separate condition, controlled by Tmax.
    pq_thermal_mass_coefficient = P["lambda_PQ"] / 3 + (math.sqrt(2) * row["M_2QD"] / P["f_a"]) ** 2 / 4
    axion["H_star_over_2pi_GeV"] = inflation["pivot"]["H_star_GeV"] / (2 * math.pi)
    axion["T_PQ_leading_thermal_GeV"] = P["f_a"] * math.sqrt(P["lambda_PQ"] / pq_thermal_mass_coefficient)
    axion["T_reheat_over_T_PQ"] = wall["T_reh"] / axion["T_PQ_leading_thermal_GeV"]
    evidence = {
        "schema": GATE["schema"], "model": P["model"],
        "parameter_sha256": digest({"inputs": P, "M_2QD": row["M_2QD"], "M_U": row["M_U"],
                                    "Lambda_sp": spectrum()["Lambda_sp"], "lambda_HS": LHS}),
        "rge": {
            **spectrum(), "central": row, "M_U": row["M_U"],
            "grids": load("spark_boxes.json"),
            "phi1_state_sha256": digest(kin["phi1_state"]),
            "beta_orders": {"gauge": 2, "SM_Yukawas": 2, "PQ_Yukawa": 1, "rotated_VL_Yukawas": 2,
                            "Phi_Yukawas": 1, "H_S_PQ_quartics": 1, "Phi_quartics": 1, "odd_relevant": 1},
            "two_loop_coverage_sha256": None,
            "decay": decay.run(row, flow),
            "generated_missing_portal": decay.generated_portal(flow, math.sqrt(2 * P["lambda_PQ"]) * P["f_a"]),
            "scope": "maximum retained loop order of each implemented projection; see coverage note",
        },
        "cosmology": {"axion": axion, "wall": wall, "inflation": inflation},
        "kinetics": kin,
        "eft": eft.run(row, flow),
    }
    for key in ("rge", "cosmology", "kinetics", "eft"):
        evidence[key]["parameter_sha256"] = evidence["parameter_sha256"]
    write("evidence.json", evidence)
    evidence = load("evidence.json")
    verdict = reduce(evidence)
    write("verdict.json", verdict)
    write("toe_parameter_card.json", parameter_card(evidence))
    print(json.dumps(verdict, sort_keys=True), flush=True)


if __name__ == "__main__":
    run()
