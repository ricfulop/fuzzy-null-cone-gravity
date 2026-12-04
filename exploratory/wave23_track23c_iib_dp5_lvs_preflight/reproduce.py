"""Build the machine-readable Wave 23C deliverables in this directory."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root

from charge_calc import charge_data
from geometry_calc import model_geometry, textbook_control
from solver_calc import (PAPER_SEED, PAPER_TAU, MT, NT, COUNTS, Periods, describe,
                         independent_fixed_point, independent_lvs_hessian,
                         lvs_control, reduce_dilaton, residual, scan_classical, try_instantons)
from verdicts import geometry_verdict, solver_verdict


HERE = Path(__file__).resolve().parent
NEXT = {
    "computation": "Compute the equivariant E3-D7 zero-mode mass matrix and its rank for the specified O(1)/D7 tachyon complexes and allowed hidden-field VEVs. Determine whether both bare charged Ext sectors can be saturated while retaining the visible quiver.",
    "success": "Exhibit full-rank allowed lifting on D3 and D4 and a nonzero pure E3 contribution, or an exact missing-rank witness in this background.",
    "cpu_core_hours_estimate": 6,
    "remote_spend_usd": 0,
}


def dump(name, data):
    (HERE/name).write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)+"\n")


def build_geometry_charges(source):
    geometry, model, integrate = model_geometry(source)
    expected_cubic = all(v == (4 if len(set(k.split(","))) == 1 else 0)
                         for k,v in geometry["cubic_tensor_sorted_indices_from_zero"].items())
    geometry["verdict"] = geometry_verdict(
        bool(model.cones), geometry["chi"] == -96,
        geometry["h11_h21"] == [4,52] and expected_cubic and geometry["c2_pairings"] == [40,4,4,4],
        all((d["cube"], d["chi_h"], d["h11"]) == (4,1,6) for d in geometry["dp5"].values()),
        geometry["involution"]["o3_count"] == 0 and geometry["involution"]["o7_euler"] == 88,
        geometry["lvs"]["negative_euler"],
    )
    return geometry, charge_data(source, geometry, model, integrate)


def solve_control():
    check_points = {}
    for convention, degrees in (("printed", (0,2,10)), ("normalized_gv", (2,8,10))):
        check_points[convention] = {str(degree): describe(PAPER_SEED,Periods(degree,convention),PAPER_TAU)
                                     for degree in degrees}
    independent = {
        "polynomial": independent_fixed_point(0, "printed"),
        "degree_10_normalized_gv": independent_fixed_point(10, "normalized_gv"),
    }
    local = {}
    for convention in ("printed", "normalized_gv"):
        local[convention] = {}
        for degree in (0,2,8,10):
            p = Periods(degree,convention)
            s = root(residual,PAPER_SEED,args=(p,),options={"xtol":1e-11,"maxfev":400})
            norm = float(np.linalg.norm(s.fun))
            local[convention][str(degree)] = {"converged_physical_residual": norm < 1e-8,
                                             "reduced_residual_l2": norm}
    classical = scan_classical(1200)
    instanton_roots = try_instantons()
    continued = {k: [] for k in instanton_roots}
    candidates = []
    for convention, roots in instanton_roots.items():
        for x in roots:
            history = []
            for degree in (2,3,4,5,6,7,8,9,10):
                p = Periods(degree,convention)
                s = root(residual,x,args=(p,),options={"xtol":1e-11,"maxfev":350})
                if np.linalg.norm(s.fun) > 1e-8:
                    history.append({"degree": degree, "converged": False})
                    break
                x = s.x
                values = describe(x,p)
                if values["tau"][1] <= 0 or values["period_norm"] <= 0:
                    history.append({"degree": degree, "converged": False})
                    break
                tau, w, matrix = reduce_dilaton(complex(*values["tau"]),complex(*values["W0"]))
                history.append({"degree": degree, "converged": True, "raw": values,
                                "reduced_g_s": float(1/tau.imag), "reduced_W0": [float(w.real),float(w.imag)],
                                "sl2z_matrix": matrix})
                if degree == 10:
                    residual_size = values["max_F_residual"]
                    candidates.append({"residual": residual_size, "g_s": 1/tau.imag,
                                       "W0": [float(w.real),float(w.imag)]})
            continued[convention].append(history)
    closest = min(candidates, key=lambda v: abs(complex(*v["W0"])-complex(-120.3,-38.86)),
                  default=None)
    control_charge = int(MT@MT+NT@NT)
    lvs = lvs_control()
    lvs["independent_scaled_hessian_eigenvalues"] = independent_lvs_hessian(lvs)
    hessian_checked = bool(np.allclose(lvs["tuned_minkowski_reduced"]["scaled_hessian_eigenvalues"],
                                      lvs["independent_scaled_hessian_eigenvalues"], atol=1e-10))
    assert hessian_checked
    tuned = lvs["tuned_minkowski_reduced"]
    lvs_matches = (round(tuned["tau_s"],2) == 2.42
                   and round(tuned["volume"]*lvs["inputs"]["As"]/1e7,2) == 2.55)
    stable_reduced_lvs = hessian_checked and min(tuned["scaled_hessian_eigenvalues"]) > 0
    return {
        "verdict": solver_verdict(control_charge, closest, lvs_matches, stable_reduced_lvs),
        "control_arxiv": "1312.0014v2",
        "flux_tilde_N": NT.tolist(), "flux_tilde_M": MT.tolist(), "D3": control_charge,
        "source_reported": {"g_s": .29, "W0": [-120.3,-38.86], "W0_abs": 126.5,
                            "LVS_leading_tau_s": 2.42, "LVS_leading_V_times_As": 2.55e7},
        "fixed_rounded_table_coordinates": check_points,
        "independent_fixed_point_check": independent,
        "local_from_table_coordinates": local,
        "classical_starts": 1200,
        "classical_positive_cone_roots_found": len(classical),
        "degree2_starts_per_convention": 320,
        "through_degree_10": continued,
        "closest_degree10_in_reduced_frame_by_complex_W0": closest,
        "degree10_invariant_entries_including_zeros": len(COUNTS),
        "lvs_from_reported_flux_numbers": lvs,
        "model_i_period_requirements": {
            "orientifold_odd_H3_rational_rank": 92, "orientifold_complex_structure_fields": 45,
            "bulk_xi_chi_minus_96": 96*1.2020569031595942854/(2*(2*np.pi)**3),
            "effective_xi_chi_minus_56_source_hypothesis": 56*1.2020569031595942854/(2*(2*np.pi)**3),
            "needs": ["phase-matched CICY mirror or period computation with integral monodromy",
                      "odd integral flux basis, intersection and parity quantization",
                      "explicit integral ISD G3 root with covering charge <= 40; determine W0 and g_s",
                      "checked alpha-prime correction and nonzero instanton prefactors",
                      "derived D7 uplift, including open modes, bulk axion and Hessian with truncation errors"],
            "full_period_followup_cpu_core_hours_planning_estimate": [80,200],
            "estimate_scope": "Order-of-magnitude after obtaining integral period data. Calibrate on a small period/flux pilot. No timing claim for deriving all periods or proving all-field stabilization."
        },
    }


def handoff(gate, geometry, charges, solver):
    return {
        "schema": 1, "track": gate["track"], "brief_sha256": gate["brief_sha256"],
        "base_commit": gate["base"], "recommendation": "HOLD",
        "core_link": 3, "C1": "OPEN", "C2": "OPEN",
        "C4_tier_A": "OPEN", "C4_tier_B": "OPEN",
        "geometry": {"verdict": geometry["verdict"], "hodge_h11_h21": geometry["h11_h21"],
                     "euler": geometry["chi"], "o7_euler": geometry["involution"]["o7_euler"],
                     "o3_count": geometry["involution"]["o3_count"]},
        "tadpole_verdict": charges["tadpole_verdict"],
        "covering_flux_cap_without_mobile_d3": charges["charges_covering"]["max_n_flux_without_mobile_d3"],
        "freed_witten_verdict": charges["freed_witten_verdict"],
        "E3": {"verdict": charges["e3"]["verdict"], "divisors": [3,4],
               "covering_ext_dims_each": charges["e3"]["divisors"]["3"]["covering_ext1_ext2_any_fixed_bundle_tachyon"],
               "possible_lifting": charges["e3"]["possible_flux_or_interaction_lifting"]},
        "odd_flux_lattice": charges["odd_flux_lattice"],
        "solver": {"verdict": solver["verdict"], "dP6_charge": solver["D3"]},
        "next": NEXT,
        "inputs": ["design_gate.json", "geometry.json", "charges.json", "solver_control.json", "Certificates.lean"],
    }


def validate_handoff(actual, expected):
    actual_text, expected_text = (json.dumps(s,sort_keys=True,allow_nan=False) for s in (actual,expected))
    if actual_text != expected_text:
        raise ValueError("Handoff differs from its replayed inputs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse-solver", action="store_true", help="Replay exact work with saved solver result")
    opts = parser.parse_args()
    gate = json.loads((HERE/"design_gate.json").read_text())
    control = gate["reachability"]["quintic"]
    assert textbook_control(control) == ("PASS", ((1,101),5))
    assert textbook_control({**control,"equation_degrees":[[4]]}) == ("FAIL",None)
    geom, charges = build_geometry_charges(gate["model"])
    solver = json.loads((HERE/"solver_control.json").read_text()) if opts.reuse_solver else solve_control()
    for name, data in (("geometry.json",geom), ("charges.json",charges), ("solver_control.json",solver),
                       ("wave24_handoff.json",handoff(gate,geom,charges,solver))):
        dump(name,data)


if __name__ == "__main__":
    main()
