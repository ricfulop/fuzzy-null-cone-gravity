"""Build handoff.json (headline fields, all derived from results/*.json) and
evidence.json (sha256 of every result, source, Lean and figure file).

build_headline() is also what the tests call: every serialized headline field
is recomputed from the results and compared with handoff.json, so editing
any field of handoff.json by hand makes the tests fail.
"""
import hashlib
import json
import os

from common import BANNED, ROOT, read_json

TRACK = "wave20-track20a-g05-enriques-quotient-flux"
CHART_PREFIXES = ("R_", "B3_", "S_", "C10_", "C41_")


def _smooth(raw, members, fields):
    ok = True
    for m in members:
        for f in fields:
            rows = raw[m][str(f)]
            ok = ok and all(v["unit"] for k, v in rows.items() if k.startswith(CHART_PREFIXES))
    return ok


def build_headline():
    inv = read_json("t1_involution.json")
    geo = read_json("t1_geometry.json")
    eu = read_json("t1_euler.json")
    sm = read_json("t1_smoothness_raw.json")
    rs = read_json("t1_resolution_smooth_raw.json")
    fl = read_json("t2_flux.json")
    sp_ = read_json("t3_spectrum.json")
    tw = read_json("t4_tau_window.json")
    comp = inv["components"]
    bp = geo["members"]["generic"]["base_points"]
    mc = geo["matter_curves"]
    lh = geo["lefschetz_h11"]
    x19 = fl["integrality_tadpole"]["x19b_point_fibre_screen"]
    h = {
        "track": TRACK,
        "verdict_G05": "OBSTRUCTED",
        "recommendation": "KILL",
        "certificate": "section exchange zeta <-> tau with k_tau != 0 forces the reflection "
                       "j -> 3 - j of the affine A4 diagram: non-split I5 on the Enriques "
                       "surface, gauge algebra sp(2) = so(5), rank 2 < 4, no chirality",
        "k_tau": comp["k_tau"],
        "tau_meets_singular_point_of_I5": fl["tau_node"]["fibre_singular_at_tau"],
        "beta4_permutation": comp["beta4_permutation_k_to"],
        "fixed_nodes": comp["fixed_nodes"],
        "orbits": comp["orbits"],
        "folded_rank": fl["diagram"]["folded_rank"],
        "unique_involution_with_0_to_k_tau": fl["diagram"]["unique_and_equals_computed_perm"],
        "su5_preserved_only_if_k_tau_is_0": fl["diagram"]["preserves_su5_iff_k_tau_is_0"],
        "quotient_gauge_algebra": "sp(2) = so(5) (non-split I5)",
        "delta_maps_10_onto_10bar": fl["weights"]["delta_maps_10_onto_10bar"],
        "delta_maps_5_onto_5bar": fl["weights"]["delta_maps_5_onto_5bar"],
        "delta_in_weyl_group": fl["weights"]["delta_in_weyl_group"],
        "invariant_flux_forces_zero_chirality": fl["zero_chirality"]["invariant_flux_forces_chi10_eq_chi5_eq_0"],
        "three_family_descending_fluxes": fl["zero_chirality"]["three_family_candidates_descending"],
        "phi1_is_calabi_yau_lift": inv["symbolic"]["jacobian_det_phi1"] == "1",
        "phi0_is_calabi_yau_lift": inv["symbolic"]["jacobian_det_phi0"] == "1",
        "papers_literal_map_is_involution": inv["group_law_Q"]["paper_literal_is_involution"],
        "papers_fixed_point_count_requires_branch_swap": fl["fixed_fibre"]["papers_count_requires_phi1_type_lift"],
        "upsilon_invariant": inv["group_law_Q"]["beta4_upsilon_equals_upsilon"],
        "beta4_upsilon_equals_2tau": inv["group_law_Q"]["beta4_upsilon_equals_2tau"],
        "chi_cover_pushforward": eu["G05_cover_chi_generic_formula"],
        "chi_formula_matches_1206_6132_eq_5_19": eu["su5_u1_restricted"]["matches_1206.6132_eq_5.19"],
        "chi_smooth_weierstrass_check": eu["smooth_weierstrass"]["matches_12c1c2_plus_360c1^3"],
        "chi_quotient_orbifold": eu["orbifold_chi_quotient"]["value"],
        "N_D3_conditional_G4_zero": fl["integrality_tadpole"]["N_D3_if_G4_zero_and_formula_valid"],
        "n_C4_Z2_points": fl["integrality_tadpole"]["n_C4_Z2_points"],
        "h11_cover_flat_count": lh["h11_cover"],
        "h11_quotient_flat_count": lh["h11_quotient"],
        "B3_c1_cubed": geo["B3_numbers"]["c1^3"],
        "B3_c1c2": geo["B3_numbers"]["c1c2"],
        "n_fixed_points_B3": geo["members"]["generic"]["fixed_points"]["n_fixed_points_B3"],
        "free_on_S_both_members": all(geo["members"][m]["fixed_points"]["free_on_S"]
                                      for m in ("generic", "paper_special")),
        "nonminimal_points_cover": bp["n_points_on_cover"],
        "nonminimal_points_quotient": bp["n_points_on_quotient"],
        "nonminimal_orders_f_g_Delta": [bp["points"]["eps+1"]["ord_f"], bp["points"]["eps+1"]["ord_g"],
                                        bp["points"]["eps+1"]["ord_Delta"]],
        "nonminimal_leading_model_fibre_dim": max(x19["max_fibre_dim_over_point_leading_model"].values()),
        "nonminimal_leading_model_resolution_smooth": x19["leading_model_resolution_smooth_all_charts"],
        "matter_curve_genera_10_5bar": [mc["10 {a5=z=0}"]["arithmetic_genus"],
                                        mc["5bar(41) {a420=z=0}"]["arithmetic_genus"]],
        "higgs_curve_arithmetic_genus_cover": mc["Higgs 5bar(44) {h=z=0}"]["arithmetic_genus"],
        "higgs_curve_nodes_cover": sm["generic"]["32003"]["Higgs_singular_u0_n"]["n_points"],
        "higgs_curve_geometric_genus_cover": mc["Higgs geometric genus (4 nodes, cover)"],
        "higgs_curve_geometric_genus_quotient": mc["Higgs geometric genus on quotient (2 nodes)"],
        "charts_smooth_two_primes_both_members": _smooth(sm, ("generic", "paper_special"), (32003, 32009)),
        "resolution_charts_smooth_32003_32009_QQ": all(
            v["unit"] for f in ("32003", "32009", "0")
            for v in rs["u1_restricted_local_model"][f].values()),
        "bulk_outer_vectors_chirals": [sp_["outer_twist"]["bulk"]["vectors"], sp_["outer_twist"]["bulk"]["chirals"]],
        "bulk_inner_vectors_chirals": [sp_["inner_twist"]["bulk"]["vectors"], sp_["inner_twist"]["bulk"]["chirals"]],
        "two_section_translation_removes_exotics": sp_["two_section_translation_removes_exotics"],
        "tau_Sv_unit_stretch_ray_value": tw["tau_Sv_on_anticanonical_ray_at_min_stretch"],
        "tau_window_points_a_at_t2": [tw["window_points"][k]["a"] for k in ("24", "25", "26")],
        "tau_window_reachable": tw["window_reachable_inside_invariant_kahler_cone"],
        "x19b_screen_commit": x19["commit"],
        "remote_spend_usd": 0,
        "pushed_or_pr": False,
    }
    return h


def sha256(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def build_evidence():
    out = {}
    for sub in ("results", "src", "lean", "figures", "inputs"):
        d = os.path.join(ROOT, sub)
        for name in sorted(os.listdir(d)):
            p = os.path.join(d, name)
            if os.path.isfile(p) and not name.endswith(".pyc"):
                out[sub + "/" + name] = sha256(p)
    for name in ("decisions.tsv", "reproduce.py"):
        out[name] = sha256(os.path.join(ROOT, name))
    return out


def canonical(obj):
    return json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"


def main():
    h = build_headline()
    text = canonical(h)
    if BANNED in text.lower():
        raise ValueError("banned token in handoff")
    with open(os.path.join(ROOT, "handoff.json"), "w", encoding="utf-8") as fh:
        fh.write(text)
    ev = {"files_sha256": build_evidence(),
          "handoff_sha256": hashlib.sha256(text.encode()).hexdigest()}
    with open(os.path.join(ROOT, "evidence.json"), "w", encoding="utf-8") as fh:
        fh.write(canonical(ev))
    return h


if __name__ == "__main__":
    print(canonical(main()))
