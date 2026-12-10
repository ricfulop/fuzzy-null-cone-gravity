"""Apply isolated quantitative counterfactuals to the unchanged target reducer."""
from copy import deepcopy
import hashlib
from math import nextafter
from pathlib import Path
from tempfile import TemporaryDirectory

from probe_a import AMD, HERE, PIN, RESULTS, TARGET, extract, read, write
from tamper import reducer


def flavour(ev, measurements):
    decay = ev["rge"]["decay"]
    q = measurements["rotations"]["up_mass_aligned"]
    d_widths, q_widths = measurements["d_widths_GeV"], q["q_widths_GeV"]
    ratios = q["ratio_channels"]
    charm = measurements["charm"]
    decay.update(
        tau_Q_s=q["tau_Q_s"], tau_D_s=measurements["tau_D_s"],
        tau_max_s=max(q["tau_Q_s"], measurements["tau_D_s"]),
        q_singular_values=q["q_sv"], d_singular_values=measurements["d_sv"],
        q_width_matrix_eigenvalues_GeV=q_widths, d_width_matrix_eigenvalues_GeV=d_widths,
        q_width_min_eigenvalue_GeV=min(q_widths), d_width_min_eigenvalue_GeV=min(d_widths),
        fcnc_ratio=max(ratios.values()), Q2_tree_Z_charm_C1_GeV_m2=q["Z_cu_C1_GeV_m2"],
        charm_C4_bound_ratio=charm["C4_bound_comparison"], charm_total_fcnc_ratio=charm["x12_total_ratio"],
    )
    for key in ("Phi1", "Phi2"):
        field = f"charm_{key.lower()}_fcnc_ratio"
        decay[field] = charm["x12_ratios"][key]
        decay["charm_phi12_fcnc_details"][field] = decay[field]


def washout(ev, results, mode, update_decoupling=False):
    kinetic = ev["kinetics"]
    measured = results[mode]
    # Use the largest physical phase inside the reducer's strict open interval
    # if even the physical endpoint cannot attain the target.
    phase = min(measured["sin_delta_fit"], nextafter(1.0, 0.0))
    kinetic["canonical_sin_delta"] = phase
    kinetic["eps_CP_canonical"] = kinetic["eps_CP_unit_sin_delta"]*phase
    samples = measured["unit_phase_eta"]
    radau = [r["Radau"] for r in samples.values()]
    kinetic["four_way_relative_spread"] = 2*(max(radau)-min(radau))/(max(radau)+min(radau))
    for label, solutions in samples.items():
        kinetic[label]["sin_delta"] = phase
        for method, unit_phase_eta in solutions.items():
            kinetic[label][method]["eta_B"] = phase*unit_phase_eta
    if update_decoupling:
        dec = measured["three_gen"]
        kinetic.update(T_dec_nuR_GeV=dec["T_dec_GeV"], gstar_rho_at_T_dec=dec["g_rho"],
                       gstar_s_at_T_dec=dec["g_s"], Delta_N_eff_3gen_full_FD_Tdec=dec["Delta_N_eff_FD"])


def shifts(ev, result):
    for channel, row in ev["eft"]["matching"].items():
        for term in row["mass_terms"]:
            delta = result["reconstructed_shifts"][term["field"]][channel]
            term["shift"] = delta
            if channel == "c_hpsi":
                scale = delta/(term["L_shift"]+term["R_shift"]) if delta else 1
                term["L_shift"] *= scale
                term["R_shift"] *= scale
                term["unaveraged_2x_shift"] = 2*delta
        row["shift"] = sum(t["shift"] for t in row["mass_terms"])
        row["unaveraged_2x_shift"] = row["shift"]*(2 if channel in {"c_R2F2", "c_hpsi"} else 1)


def evaluate(repo, flavour_results, kinetics, eft):
    with TemporaryDirectory(prefix="w51-r5-repairs-") as directory:
        root = Path(directory)
        extract(repo, root, TARGET, AMD)
        lane = root/TARGET
        path = lane/"results/evidence.json"
        baseline = read(path)
        digest = hashlib.sha256((lane/"verdict.py").read_bytes()).hexdigest()
        cases = {
            "F0": ((), True, "unaltered pinned evidence"),
            "F1": (("flavour",), False, "mass-basis and charm substitution, unextended gauge trajectories"),
            "F2": (("crossed",), True, "CP-normalized Phi2 collision-kernel substitution in baryon washout"),
            "F3": (("eft",), False, "Wilson moments with archived threshold couplings and live payloads"),
            "F123": (("flavour", "crossed", "eft"), False, "joint substitution of the computed sectors"),
            "F2_legacy_multiplier": (("legacy",), False, "double-counting control with CP-summed rates and inherited 1.5 multiplier"),
            "F2_s_only": (("s_only",), False, "matched s-channel control with physical phase fit"),
            "F2_with_Tdec": (("crossed", "tdec"), False, "full decoupling transfer compatibility check"),
            "F123_with_Tdec": (("flavour", "crossed", "tdec", "eft"), False, "joint transfer compatibility check"),
        }
        repaired = {}
        for name, (steps, complete, scope) in cases.items():
            ev = deepcopy(baseline)
            if "flavour" in steps:
                flavour(ev, flavour_results)
            if "crossed" in steps:
                washout(ev, kinetics, "RIS_crossed_CP_normalized", update_decoupling="tdec" in steps)
            if "s_only" in steps:
                washout(ev, kinetics, "RIS_s_channel")
            if "legacy" in steps:
                washout(ev, kinetics, "RIS_and_crossed")
            if "eft" in steps:
                shifts(ev, eft)
            write(path, ev)
            row = reducer(lane)
            repaired[name] = {
                "verdict": row["verdict"], "pillars": row.get("pillars", {}), "reason": row.get("reason", ""),
                "scope": scope, "physical_counterfactual_complete": complete,
                "failed_kinetic_histories": [
                    label for label, ok in row.get("diagnostics", {}).get("kinetics_4way", {}).items() if not ok
                ],
            }
        return {"baseline": PIN, "target_reducer_sha256": digest, "sets": repaired}


if __name__ == "__main__":
    write(RESULTS/"repair_sets.json", evaluate(HERE.parents[1], read(RESULTS/"decay.json"),
                                               read(RESULTS/"kinetics.json"), read(RESULTS/"eft.json")))
