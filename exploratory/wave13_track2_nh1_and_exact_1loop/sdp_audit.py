"""Replay the frozen proxy and solve the finite-transfer one-loop diagnostic."""

import re
from fractions import Fraction

import numpy as np

from common import read_result, save_result
from dispersion import finite_system, legacy, moments, wave12
from spectral import SPECTRA, all_plus_coefficient, forward_matter_trace, matter_weight, optical_cut

R_ORDERS = (8, 10)
SVD_TOLERANCES = (1e-8, 3e-5)
OBJECTIVES = {"g0_max": 0, "g2_max": 1, "a3_max": 3}
PLANCK = wave12.pc.M_PL_GEV
MZ = wave12.pc.M_Z_GEV
RESOLUTION = .01


def solve(system, rhs, index, lam=None, floors=(0., 0.), whiten=None):
    """Keep each status and audit feasibility in the unprojected equality rows."""
    tolerance, objective = index
    try:
        out = legacy._solve_rescaled_sdp(system, rhs, objective, True, lam, "std",
                                         floors, tolerance, True, whiten)
    except AssertionError as exc:
        match = re.fullmatch(r"SDP failed \((\w+)\) at obj=\d+, corner=std", str(exc))
        if not match:
            raise
        return {"status": match[1], "value": None, "accepted": False}
    ok = out["rel_eq_res"] <= 1e-4 and out["rel_dual_gap"] <= 1e-5
    return {
        "status": out["status"], "value": out["obj_phys"], "accepted": ok,
        "unprojected_relative_equality_residual": out["rel_eq_res"],
        "relative_duality_gap": out["rel_dual_gap"],
        "rows_kept": out["svd_rows_kept"], "rows_total": out["svd_rows_total"],
    }


def benchmark_points():
    wave11 = read_result("wave11_pillar1_orientifold_sm_moduli", "module1b_results.json")
    w11_point = wave11["primary_stabilized_vacuum"]["fourway_closure_and_bounds"]
    track2 = read_result("wave13_track2_nh1_and_exact_1loop", "closure_results.json")
    closure = track2["conditional_closure"]
    sm = (
        ("BridgeB_low", 7.68e17), ("BridgeB_high", 1.80e18),
        ("Wave10_Ms", wave12.pc.M_S_BENCHMARK_GEV), ("Wave10_gap", wave12.pc.M_GAP_BENCHMARK_GEV),
        ("Wave11_Ms", w11_point["M_s_GeV"]), ("Wave11_gap", w11_point["M_gap_GeV"]),
        ("Track2_conditional_volume_Ms", closure[0]["conditional_M_s_GeV"]),
        ("Track2_conditional_D6_Ms", closure[1]["conditional_M_s_GeV"]),
    )
    points = [(name, mass, "SM") for name, mass in sm]
    points.extend(("BridgeB_high", 1.80e18, theory) for theory in ("GR", "MSSM", "MSSM_SUGRA"))
    return points


def cut_summary():
    points = {}
    for name, spec in SPECTRA.items():
        coeff = tuple(forward_matter_trace(m) for m in range(3))
        weighted = sum(w*n for w,n in zip(coeff,(spec.scalars,spec.weyl,spec.vectors)))
        points[name] = {
            "matter_helicity_dofs_with_specified_gravitinos": spec.matter_dofs,
            "all_plus_rational_amplitude_prefactor": str(all_plus_coefficient(spec)),
            "all_plus_absorptive_part": 0.0,
            "s0_s1p2_s1_opposite_helicity_forward_trace_over_GNs_sq": str(weighted),
            "samples": {str(j): optical_cut(j,1.,1.,RESOLUTION,spec) for j in range(17)},
        }
    return {"trace_weights": [str(forward_matter_trace(m)) for m in range(3)],
            "J4_weights": [str(matter_weight(4,m)) for m in range(4)],
            "proxy_c_gr_lowj": str(Fraction(261,30)/120), "spectra": points}


def main():
    runs = []
    tree = []
    for r in R_ORDERS:
        base = wave12._build_ir_smeared_system(R=r)
        exact = finite_system(base)
        for tol in SVD_TOLERANCES:
            tree.append({
                "R": r, "svd_tol": tol,
                "finite_transfer": {name: solve(exact,exact["v_pole"],(tol,j),None,whiten=1.)
                                    for name,j in OBJECTIVES.items()},
            })
        for name, mass, theory in benchmark_points():
            lam = (mass/PLANCK)**2
            old_theory = {"GR":"Pure_GR", "SM":"SM_plus_GR",
                          "MSSM":"MSSM_plus_GR", "MSSM_SUGRA":"MSSM_plus_GR"}[theory]
            old_rhs, floors, old_running, _ = legacy._build_ir_rhs_and_floors(base,old_theory,mass,MZ,lam)
            terms = moments(exact,lam,SPECTRA[theory],RESOLUTION)
            refined = moments(exact,lam,SPECTRA[theory],RESOLUTION,order=64)
            max_quad_diff = max(float(np.max(np.abs(terms[k]-refined[k]))) for k in terms)
            exact_rhs = exact["v_pole"]+sum(refined.values())
            first = slice(0,r+1)
            norm = np.linalg.norm(exact["v_pole"][first])
            legacy_rhs = old_rhs + floors[0]*base["v_g0"] + floors[1]*base["v_g2"]
            for tol in SVD_TOLERANCES:
                result = {}
                for label,j in OBJECTIVES.items():
                    # Reproduce the archived equilibration in the replay. Use
                    # fixed whitening in the diagnostic to isolate SVD rank.
                    before = solve(base,old_rhs,(tol,j),lam,floors)
                    after = solve(exact,exact_rhs,(tol,j),lam,whiten=1.)
                    compatible = before["accepted"] and after["accepted"] and before["value"] > 0
                    result[label] = {
                        "Wave12_proxy_replay": before, "finite_transfer_one_loop": after,
                        "diagnostic_percent_change": 100*(after["value"]/before["value"]-1)
                            if compatible and theory != "MSSM" else None,
                    }
                runs.append({
                    "benchmark":name, "theory": theory, "mass_input_GeV": mass, "lambda_Pl": lam,
                    "R":r, "svd_tol": tol, "balanced_soc": True,
                    "analytic_loop_rows": {k: v.tolist() for k,v in refined.items()},
                    "max_arc_quadrature_change":max_quad_diff,
                    "B2_loop_correction_norm_over_tree": {
                        "finite_transfer":float(np.linalg.norm((exact_rhs-exact["v_pole"])[first])/norm),
                        "Wave12_proxy_replay":float(np.linalg.norm((legacy_rhs-base["v_pole"])[first])/norm),
                    },
                    "Wave12_rg_proxy": old_running, "objectives": result,
                })
                states = [v["finite_transfer_one_loop"]["status"] for v in result.values()]
                print(f"R={r} tol={tol:g} {name} {theory}: {' '.join(states)}",flush=True)
    archived = read_result("wave12_pillar2_loop_positivity_and_modular_gravity", "module2d_results.json")
    save_result("loop_results.json", {
        "massless_cuts": cut_summary(), "soft_resolution_over_gap": RESOLUTION,
        "forward_reference_p_over_gap": RESOLUTION, "tree_controls":tree,
        "runs":runs,
        "archived_Wave10_Wilson_points":archived["loop_shifted_string_compatibility"]["evaluated_points"],
        "physical_shifts": {
            "g0_g2_a3_percent":None, "BridgeB_mass_ceiling_percent":None,
            "reason":"The finite-transfer solve is a restricted matching diagnostic. "
                     "The physical UV map requires a unitary resolution scheme, additional EFT data, "
                     "and for finite masses an explicit threshold spectrum."
        },
    })


if __name__ == "__main__":
    main()
