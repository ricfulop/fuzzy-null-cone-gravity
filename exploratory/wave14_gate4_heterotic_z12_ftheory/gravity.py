"""Joint finite-cone check of the generic tree benchmark on pinned Attack 1 kernels."""
import argparse
from hashlib import sha256
import importlib.util
import json
from math import pi, sqrt
from pathlib import Path
import sys

import clarabel
import mpmath as mp
import numpy as np
from scipy.sparse import csc_matrix, coo_matrix, vstack


ATTACK_PATH = Path("exploratory/nonstring_4d_graviton/attack1_extremal_spectrum")


def solve_fixed_point(system, g0):
    """One equality RHS for all helicities and coordinates, with PSD blocks."""
    scalar = system["M_sc_s"]
    p, q, r = (system[key] for key in ("M_0p_s", "M_4p_s", "M_04_s"))
    eq = np.concatenate((scalar, p, q, r)).T
    rhs = system["v_pole_s"] + g0*system["v_g0_s"]  # a3=f0=0
    n, m = len(scalar), len(p)
    dim = n+3*m
    row = list(range(n))
    col = list(range(n))
    entries = [-1.0]*n
    for j in range(m):
        first = n+3*j
        row.extend((first, first, first+1, first+1, first+2))
        col.extend((n+j, n+m+j, n+j, n+m+j, n+2*m+j))
        entries.extend((-1, -1, -1, 1, -2))
    inequalities = coo_matrix((entries, (row, col)), shape=(dim, dim))
    mat = vstack((csc_matrix(eq), inequalities), format="csc")
    cones = [clarabel.ZeroConeT(len(rhs)), clarabel.NonnegativeConeT(n)]
    cones.extend(clarabel.SecondOrderConeT(3) for _ in range(m))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 2
    sol = clarabel.DefaultSolver(csc_matrix((dim, dim)), np.zeros(dim), mat,
                                 np.r_[rhs, np.zeros(dim)], cones, settings).solve()
    result = {"status": str(sol.status), "scalar_rows": n, "psd_blocks": m,
              "equalities": len(rhs), "scaled_residual_inf": None,
              "minimum_scalar_weight": None, "minimum_psd_eigenvalue": None}
    if str(sol.status) in ("Solved", "AlmostSolved"):
        x = np.array(sol.x)
        u, v, w = x[n:n+m], x[n+m:n+2*m], x[n+2*m:]
        result.update(scaled_residual_inf=float(np.max(np.abs(eq@x-rhs))),
                      minimum_scalar_weight=float(np.min(x[:n])),
                      minimum_psd_eigenvalue=float(np.min((u+v-np.hypot(u-v, 2*w))/2)))
    return result


def scales():
    # Equal-helicity counting convention, at a scale above SUSY splittings.
    counts = {"visible_mssm": 4*(49+12), "gravity_multiplet": 4,
              "geometric_and_dilaton_chiral_multiplets": 4*(1+1+4)}
    base = sum(counts.values())
    mplanck = 2.435e18  # reduced Planck normalization in GeV, an input
    return {
        "partial_helicity_counts": counts,
        "unbroken_e8_increment": 4*248,
        "d8_increment_above_confinement": 4*120,
        "heuristic_species_scale_GeV": {
            "visible_geometry_gravity_only": mplanck/sqrt(base),
            "with_e8": mplanck/sqrt(base+4*248),
            "with_d8": mplanck/sqrt(base+4*120),
        },
        "input_reduced_planck_GeV": mplanck,
        "tree_string_scale_over_planck": "g_s*sqrt(pi/v) = g_4_string",
        "reference_tree_level_one_alpha4": "1/25",
        "reference_tree_oscillator_GeV": mplanck*sqrt(4*pi/25),
        "reference_volume_upper_if_g_s_below_one": 25/4,
        "volume_convention": "V_string=(2*pi*sqrt(alpha_prime))^6*v; M_string=1/sqrt(alpha_prime)",
        "compactification_scales_GeV": None,
        "unbroken_n1_minkowski_on_shell_only": {
            "R3_cubic": 0, "weyl_F2_cubic": 0, "all_plus_R4": 0, "mixed_helicity_R4": None,
        },
        "matched_vacuum_wilson_coefficients": {"R3": None, "R4": None, "RF2": None},
    }


def load_gate0(directory):
    source = directory / "export_hardened_farkas.py"
    spec = importlib.util.spec_from_file_location("gate0_farkas", source)
    verifier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verifier)
    return verifier, sha256(source.read_bytes()).hexdigest()


def farkas_control(verifier, system, point_name, g0):
    rhs = system["v_pole_s"] + g0*system["v_g0_s"]
    dual = verifier.solve_max_margin_farkas(system, rhs)
    result = {key: dual[key] for key in ("status", "t_margin", "min_sc", "min_psd")}
    if min(dual["t_margin"], dual["min_sc"], dual["min_psd"]) > 0:
        integer_dual = [int(round(x / dual["y_max_abs"] * 10**12)) for x in dual["y"]]
        result["exact_raw_fraction_check"] = verifier._verify_raw_fraction_dual(
            point_name, system["M_sc_s"], system["M_0p_s"], system["M_4p_s"],
            system["M_04_s"], rhs, integer_dual)
        result["integer_dual"] = integer_dual
    return result


def benchmark(repo, gate0_dir=None):
    attack = repo / ATTACK_PATH
    sys.path.insert(0, str(attack))
    import exact_sum_rules_4d as esr

    verifier, gate0_hash = load_gate0(gate0_dir) if gate0_dir else (None, None)
    results = []
    for order, n_m2, n_b, j_max in ((6, 6, 8, 8), (8, 24, 36, 20), (8, 48, 72, 40)):
        context = esr.build_context(R=order, p_max_f=0.995, p_ir_f=0.01,
                                    n_m2=n_m2, n_b=n_b, j_max_discrete=j_max)
        system = esr.equilibrate_system(context)
        points = {"heterotic": float(2*mp.zeta(3)+1),
                  "type_ii": float(2*mp.zeta(3)), "g0_50": 50.0}
        point_results = {}
        for name, g0 in points.items():
            entry = {"g0": g0, **solve_fixed_point(system, g0)}
            if verifier:
                entry["gate0_dual"] = farkas_control(verifier, system, name, g0)
            point_results[name] = entry
        results.append({"settings": {"R": order, "p_max": 0.995, "p_ir": 0.01,
                                     "n_m2": n_m2, "n_b": n_b, "j_max": j_max},
                        "points": point_results})
    return {
        "scope": "Generic dilaton-subtracted tree controls; standard finite Attack 1 cone",
        "attack_kernel_sha256": sha256((attack / "exact_sum_rules_4d.py").read_bytes()).hexdigest(),
        "gate0_verifier_sha256": gate0_hash,
        "coordinates": {"g0": "2*zeta(3)+1", "a3": 0, "f0": 0},
        "on_shell_tree_reference_in_gap_units": {
            "alpha3_times_gap4": "0", "alpha4_times_gap6": "zeta(3)+1/2",
            "alpha4_prime_times_gap6": "zeta(3)+1/2", "alpha4_tilde_times_gap6": "0 (parity-even benchmark)",
        },
        "finite_grid_solves": results,
        "track4_anchors": {"linear_photon_liv_scale_lower_GeV": 1e20,
                           "photon_birefringence_parameter_upper": 3.27e-12,
                           "imply_a3_zero": False},
        "scales": scales(),
        "gate2_matched_point": None,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("gravity_results.json"))
    parser.add_argument("--gate0-dir", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(benchmark(args.repo_root, args.gate0_dir), indent=2, allow_nan=False) + "\n")
