"""Run Wave 23D from exact input vectors and write the audit packet."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from couplings import coupling_replay
from lean_replay import lean_source, verify_lean
from marked_model import embedding, free_pair_replay, invariance
from spectrum_replay import HIDDEN_LIFT, spectrum
from vacuum_replay import anomaly_replay, d_terms, operator_screen, unbroken_continuous, vacuum_polynomials


ROOT = Path(__file__).resolve().parent


def json_default(v):
    if isinstance(v, Fraction):
        return int(v) if v.denominator == 1 else str(v)
    raise TypeError(type(v).__name__)


def encode(value):
    return json.dumps(value, default=json_default, allow_nan=False, ensure_ascii=False, indent=2) + "\n"


def json_read(path):
    def bad_constant(text):
        raise ValueError(f"Non-finite JSON constant {text}")

    def unique_object(items):
        result = dict(items)
        if len(result) != len(items):
            raise ValueError("Duplicate JSON key")
        return result

    return json.loads(path.read_text(), parse_constant=bad_constant, object_pairs_hook=unique_object)


def data_replay():
    design = json_read(ROOT / "design_gate.json")
    spec = design["input"]
    data = embedding(spec)
    modular = invariance(data)
    if modular["status"] != "PASS":
        raise ValueError("Marked modular-invariance gate fails")
    sp = spectrum(spec)
    sp["modular_invariance"] = modular
    sp["free_cover_pairs_replayed"] = free_pair_replay(data)
    fields = {f["label"]: f for f in sp["matter"]}
    unbroken = unbroken_continuous(fields, spec, sp)
    d = d_terms(fields, spec, sp["anomalies"]["trace_vector"])
    f = vacuum_polynomials(fields, spec)
    f["D_stratum_plus_geometric_moduli_excluding_dilaton"] = unbroken["D_stratum_dimension_excluding_geometric_moduli"] + 6
    f["generic_independent_constraint_directions"] = sum(x["generic_rank"] for x in f["constraint_gradients"].values())
    f["dimension_count_if_transverse_solutions_exist"] = (
        f["D_stratum_plus_geometric_moduli_excluding_dilaton"] - f["generic_independent_constraint_directions"]
    )
    mass = coupling_replay(fields)
    z = {
        "formula": "q_X + R_2 + 2*n3 + p_sh . Cartan_lift modulo 4",
        "R_superpotential": 2, "Cartan_lift": HIDDEN_LIFT,
        "qx_generator": spec["qx"], "generator_order": 4,
        "fields": [
            {key: field[key] for key in ("label", "sector", "localization", "X", "R2", "ground_h_momentum",
                                        "R_unlifted", "R_components")}
            for field in sp["matter"]
        ],
        "geometric_moduli_charge": 0,
        "dilaton": {"fermion_charge": -1, "axion_has_affine_GS_shift": True},
        "anomalies": anomaly_replay(sp),
    }
    ops = operator_screen(fields, unbroken["charges_by_component"])
    vac = {
        "D_flat": d, "F_flat": f, "unbroken": unbroken, "operator_selection": ops,
        "couplings": mass,
        "nonperturbative": {
            "spurion_R": 2, "dimension_four_odd_under_matter_parity": True,
            "mu_parametric": "O(m_3/2) in gravity mediation",
            "C5_parametric_GeV_inverse": "O(m_3/2 / M_Pl^2) with a charge-2 superpotential spurion",
            "example_m_3_2_GeV": 1000, "example_M_Pl_GeV": 2.435e18,
            "example_C5_GeV_inverse": 1000 / (2.435e18)**2,
            "computed_rate": False,
        },
        "long_range_comparison": {
            "source": "arXiv:2507.02723, final MICROSCOPE recast for a vector with m < 1e-14 eV",
            "g_B_minus_L_limit": 1.1e-25, "illustrative_g_string": 0.7,
            "illustrative_tree_level_g_B_minus_L": 0.7 / float(unbroken["visible_B_minus_L_level"])**0.5,
        },
    }
    return design, sp, z, vac


def handoff(design, sp, z, vac):
    u = vac["unbroken"]
    c = vac["couplings"]
    f = vac["F_flat"]
    a = z["anomalies"]
    obs_failure = len(u["massless_abelian"]) > 1 and u["charged_singlet_positive"] > u["charged_singlet_negative"]
    return {
        "track": "23D", "model": "Kappl et al. 1012.4574v1",
        "base": design["base"], "design_commit": "81fe2300f1c64d38ee3c547edf9feacc6c0a54e7",
        "core_link": 3,
        "recommendation": "KILL_MARKED_VEV_SUPPORT" if obs_failure else "HOLD",
        "consistency": sp["modular_invariance"]["status"],
        "C2": "FAIL" if obs_failure else "OPEN",
        "C4_tier_A": "FAIL" if obs_failure else "OPEN",
        "C4_tier_B": "OPEN", "C1": "OPEN", "C3": "PARTIAL",
        "spectrum": {
            "sectors": sp["sectors"], "matter_representations": sp["representation_count"],
            "matter_weights": sp["weight_count"], "k_Y": sp["k_Y"],
            "fractional_charge_exotics": len(sp["fractional_charge_exotics"]),
        },
        "obstruction": {
            "generator": u["extra_generator"], "level": u["extra_level"], "visible_relation": u["visible_relation"],
            "massless_U1s": u["massless_abelian"], "FI_trace_orthogonal": u["orthogonal_to_FI_trace"],
            "VEV_weight_rank": vac["D_flat"]["Cartan_VEV_weight_rank"],
            "nonabelian_invariant_charge_rank": u["invariant_composite_charge_rank"],
            "extra_charged_SM_singlet_counts": [u["charged_singlet_positive"], u["charged_singlet_negative"]],
            "all_elementary_extra_charged_SM_singlets_parity_odd": u["charged_singlet_all_parity_odd"],
        },
        "surviving_checks": {
            "VEV_R_neutral": vac["D_flat"]["support_R_all_zero"], "D_flat": vac["D_flat"]["status"],
            "F_flat": f["status"], "F_gradient_rank": f["generic_independent_constraint_directions"],
            "GS_A3_A2_Agrav": [a["unlifted_nonabelian"]["SU(3)_C"], a["unlifted_nonabelian"]["SU(2)_L"], a["A_gravity_unlifted"]],
            "generic_Higgs_triplet_ranks": [c["Higgs"]["formal_rank"], c["triplets"]["formal_rank"]],
            "bare_trilinear_ranks": [c["leading_Yukawas"][k]["generic_structural_rank"] for k in ("up", "down", "lepton")],
        },
        "next_computation": {
            "kind": "cross-family audit of the marked Cartan and Stückelberg mass kernel",
            "stop": "Check generator and spectral charges, and whether any axion in the marked phase can lift it. If all axions are neutral, retain the scoped obstruction.",
            "max_local_cpu_core_hours": 2,
        },
        "remote_spend_usd": 0, "pushed": False, "pull_request": False,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-lean", action="store_true")
    args = parser.parse_args()
    design, sp, z, vac = data_replay()
    outputs = {"spectrum.json": sp, "z4r_charges.json": z, "vacuum.json": vac,
               "wave24_handoff.json": handoff(design, sp, z, vac)}
    for name, data in outputs.items():
        (ROOT / name).write_text(encode(data))
    (ROOT / "Checks.lean").write_text(lean_source(design["input"], sp, vac))
    if args.verify_lean:
        lean = verify_lean(ROOT / "Checks.lean")
        (ROOT / "lean_status.json").write_text(encode(lean))
    print(encode(outputs["wave24_handoff.json"]), end="")


if __name__ == "__main__":
    main()
