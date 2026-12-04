"""Independent science. Use upstream_check.py for the pinned checkout hygiene replay."""
import json
from pathlib import Path

import sympy as sp

import gut
import parent
import unification as s1

HERE = Path(__file__).resolve().parent
R = sp.Rational

OPERATORS = {
    "up": "Q u Hu", "down": "Q d Hd", "lepton": "L e Hd", "mu": "Hu Hd",
    "LHu": "L Hu", "LQD": "L Q d", "LLE": "L L e", "UDD": "u d d",
    "QQQL": "Q Q Q L", "udue": "u d u e",
}


def selection():
    odd_fields = {
        "Y31_M2": "Q u d L e", "Y32_M1": "u d e Hu Hd", "G01_tau41": "Q u d L e",
        "lepton": "L e", "baryon": "Q u d", "tau43_odd_5bar": "L d",
        "tau43_even_5bar": "", "plain_QSM": "",
    }
    result = {}
    for entry, odd in odd_fields.items():
        charges = {key: sum(field in odd.split() for field in op.split()) % 2
                   for key, op in OPERATORS.items()}
        result[entry] = {"odd_fields": odd.split(), "operator_parities": charges,
                         "Hd_and_L_distinct": ("Hd" in odd.split()) != ("L" in odd.split()),
                         "passes": all(charges[k] == 1 for k in ("LQD", "LLE", "UDD")) and
                         all(charges[k] == 0 for k in ("up", "down", "lepton", "mu"))}
    return result


def ratio(x):
    return R(6,5)*(2*x-R(1,2)-R(2,3))


def serial(obj):
    if isinstance(obj, dict):
        return {key: serial(value) for key, value in obj.items()}
    if isinstance(obj, (tuple, list)):
        return [serial(value) for value in obj]
    if isinstance(obj, sp.Integer):
        return int(obj)
    if isinstance(obj, sp.Rational):
        return str(obj)
    return obj


def computation():
    f2 = s1.run()
    f2["lin_weigand_IA"] = s1.lin_weigand_ia()
    f5 = parent.run()
    g01 = gut.run()
    parity = selection()
    result = {"F2": f2, "F5": f5, "G01": g01, "selection": parity}
    y31k = f2["y31_vertices"][0][0]
    u = next(row for row in f5["resultants"] if row["node"] == "f1")
    qy, qp, _ = u["segment_component"]
    d8_equal = f2["d8_equal_couplings"][0]
    handoff = {
        "F2": {
            "height_vector_K_W2_W3": [2, *[h["stack_coefficient"] for h in
                                          f2["height_representatives"]["Y31"]]],
            "top_orbits": f2["orbit_sizes"], "min_tree_ratio": ratio(y31k),
            "Y31_witness_K_S7_S9": list(f2["y31_vertices"][1]),
            "Y31_optimal_vertices": f2["y31_vertices"],
            "Y31_equal_twist_ratio": ratio(f2["y31_slice"][0][0]),
            "d3_off_min": ratio(f2["d3_off_vertices"][0][0]),
            "I_x_A_option_5_S1_point_K_alpha_beta": f2["lin_weigand_IA"]["equal_coupling_points"][0],
            "joint_threshold_floor_relative_to_common_target": (ratio(y31k)-1)/(ratio(y31k)+1),
        },
        "F5": {
            "canonical_K_S7_S9": d8_equal,
            "sin2": 1/(1+R(5,3)*ratio(d8_equal[0])),
            "charges_u_antiquark_Y_prime": [-qy, -qp],
            "inherited_parity_u_antiquark": int(-3*qp)%2,
            "surviving_u_antiquark_locus": u["residual_locus"],
            "ordinary_nonabelian_branches_excluding_Q": len(f5["resultants"])+len(f5["split_loci"]),
            "forbids_all_UDD_with_three_down_families_under_inherited_Z2":
                bool(int(-3*qp)%2),
            "continuous_up_and_rpv_assignments": len(
                f5["selection"]["up_allowed_rpv_forbidden_by_continuous_charge"]),
            "continuous_full_mssm_assignments": len(f5["selection"]["also_down_lepton_mu"]),
        },
        "G01": {
            "kernel_ranks": {b["name"]: [d["kernel_rank"] for d in b["toric"]] for b in g01},
            "nef_extreme_ray_counts": [len(b["nef_rays"]) for b in g01],
            "flat_compatible_primitive_rays": [len(b["fiber_classes"]) for b in g01],
        },
        "S2_pass": [name for name, entry in parity.items() if entry["passes"]],
    }
    return serial(result), serial(handoff)


if __name__ == "__main__":
    evidence, handoff = computation()
    for name, payload in (("evidence.json", evidence), ("handoff.json", handoff)):
        (HERE / name).write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)+"\n")
