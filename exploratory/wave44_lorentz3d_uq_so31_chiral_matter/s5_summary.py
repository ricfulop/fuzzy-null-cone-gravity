"""Stage 5: assemble the summary consumed by the frozen reducer and apply verdict.reduce.

Reads results/s0..s4 and results/lean_status.json; writes results/summary.json (exactly the reducer input)
and results/verdict.json (the reducer output, the preregistered comparison, the non-gating 3D-B1 flags computed
with the same frozen functions, and a digest of the diagnostics that the report quotes). No threshold or rule
lives here.
"""
from __future__ import annotations

import json
import math

import common as C  # noqa: E402
import verdict as V

DESIGN = json.loads((C.HERE / "design_gate.json").read_text(encoding="utf-8"))
HOPF_KEYS = ("closure_residual_max", "coassociativity_residual_max", "r_matrix_residual_max", "qybe_residual_max",
             "star_hopf_residual")
COMM_KEYS = ("gg_worst_by_rung", "gf_worst_by_rung", "exact_commutators_max_abs", "closed_form_max_abs")
CHIRAL_KEYS = ("mirror_components_total", "centrality_residual_max", "weyl_intertwiner_dim", "casimir_gap_min",
               "anomaly_sums_zero")
SEW_KEYS = ("graded_ghosts_total", "graded_chain_min_rel_eig", "koszul_identity_residual_max")
AREA_KEYS = ("alpha_local_top", "subdivision_max_dev_nats")
UNI_KEYS = ("posdef_by_rung", "certificate_by_rung", "ir_herm_lb_by_rung")


def slope(values: list):
    s = V.scaling_slope([float(v) for v in values])
    return s if math.isfinite(s) else None


def design_block(kind: str, s1: dict, s2: dict, s3: dict) -> dict:
    return {
        "hopf": {k: s1[kind][k] for k in HOPF_KEYS},
        "comm15": {k: s1[kind][k] for k in COMM_KEYS},
        "chirality": {k: s3[kind]["chirality"][k] for k in CHIRAL_KEYS},
        "sewing": {k: s3[kind]["sewing"][k] for k in SEW_KEYS},
        "area": {k: s3[kind]["area"][k] for k in AREA_KEYS},
        "unitarity": {k: s2[kind][k] for k in UNI_KEYS},
    }


def build_summary(s0: dict, s1: dict, s2: dict, s3: dict, s4: dict, ln: dict) -> dict:
    return {
        "common": {k: s0["gate_fields"][k] for k in ("w43_ir_reproduction_max_rel", "inv2_qgn_closed_form_max_abs",
                                                     "construction_validity_max_rel")},
        "lean": {"errors": ln["errors"], "warnings": ln["warnings"], "sorry": ln["sorry_count"],
                 "theorems": ln["theorem_count"], "mutations_total": ln["mutations_total"],
                 "mutations_killed": ln["mutations_killed"]},
        "theorem_a_3d": dict(s4["gate_fields"]),
        "designs": {d: design_block(d, s1, s2, s3) for d in V.DESIGNS},
    }


def design_digest(kind: str, s1: dict, s2: dict, s3: dict) -> dict:
    a, b, c = s1[kind], s2[kind], s3[kind]
    top = a["comm15_rows"][-1]
    sew_top = c["sewing_rows"][-1]
    return {
        "p_top": top["p"],
        "comm15_top": {mod: {"worst_numeric": top[mod]["worst_numeric"],
                             "worst_closed_form": top[mod]["worst_closed_form"],
                             "deformed_pairs": top[mod]["deformed_pairs_above_1e-14"],
                             "exact_max_numeric": top[mod]["exact_max_numeric"]} for mod in ("f", "g", "gf", "gg")},
        "gg_worst_by_rung": a["gg_worst_by_rung"], "gf_worst_by_rung": a["gf_worst_by_rung"],
        "gg_slope": slope(a["gg_worst_by_rung"]), "gf_slope": slope(a["gf_worst_by_rung"]),
        "gg_times_p2_top": a["gg_times_p2_top"],
        "exact_commutators_max_abs": a["exact_commutators_max_abs"], "closed_form_max_abs": a["closed_form_max_abs"],
        "hopf": {k: a[k] for k in HOPF_KEYS},
        "lorentz_star_orientation": a["lorentz_star_orientation"],
        "lorentz_star_compatible_max": a["lorentz_star_compatible_max"],
        "lorentz_star_anti_compatible_max": a["lorentz_star_anti_compatible_max"],
        "compact_star_compatible_max": a["compact_star_compatible_max"],
        "compact_star_anti_compatible_max": a["compact_star_anti_compatible_max"],
        "lorentz_star_wrong_orientation_by_rung": a["lorentz_star_wrong_orientation_by_rung"],
        "lorentz_star_wrong_orientation_slope": slope(a["lorentz_star_wrong_orientation_by_rung"]),
        "braid_ff_minus_one_eigenvalues": a["braid_ff_minus_one_eigenvalues"],
        "uv": {"posdef_any": any(b["posdef_by_rung"]), "certificate_all": all(b["certificate_by_rung"]),
               "lorentz_forms_top": b["lorentz_forms_top"], "isotropic_top": b["isotropic_top"],
               "singlet_dim_top": b["singlet_dim_top"], "lorentz_margin_by_module_top": b["lorentz_margin_by_module_top"],
               "lorentz_margin_max": b["lorentz_margin_max"], "best_inertia_top": b["lorentz_best_inertia_top"],
               "generic_inertia_top": b["lorentz_generic_inertia_top"],
               "invariance_residual_max": b["lorentz_invariance_residual_max"],
               "self_adjoint_residual_max": b["lorentz_self_adjoint_residual_max"],
               "compact_margin_min": b["compact_margin_min"], "compact_posdef_at_margin_areas":
                   b["compact_posdef_at_margin_areas"], "margin_areas": b["margin_areas"],
               "dense_cross_check_agrees": b["dense_cross_check_agrees"]},
        "ir": {"lb_by_module_top": b["ir_herm_lb_by_module_top"], "lb_by_rung": b["ir_herm_lb_by_rung"],
               "lb_slope": slope(b["ir_herm_lb_by_rung"]),
               "random_inner_product_min_ratio": b["random_inner_product_min_ratio"],
               "compact_K_antihermiticity_max": b["compact_K_antihermiticity_max"],
               "compact_L_two_particle_defect_by_rung": b["compact_L_two_particle_defect_by_rung"],
               "compact_L_two_particle_defect_slope": b["compact_L_two_particle_defect_slope"]},
        "chirality": dict(c["chirality"]),
        "chirality_products_top": c["chirality_rows"][-1]["products"],
        "sewing": {"naive_ghosts_per_area": sew_top["ghosts"]["f_naive"],
                   "fullword_ghosts_per_area": sew_top["ghosts"]["f_fullword"],
                   "graded_ghosts_per_area": sew_top["ghosts"]["f_graded"],
                   "bosonic_ghosts_per_area": sew_top["ghosts"]["b"],
                   "mixed_naive_ghosts_per_area": sew_top["mixed_ghosts"]["f_naive"],
                   "mixed_fullword_ghosts_per_area": sew_top["mixed_ghosts"]["f_fullword"],
                   "mixed_graded_ghosts_per_area": sew_top["mixed_ghosts"]["f_graded"],
                   "graded_chain_min_rel_eig": c["sewing"]["graded_chain_min_rel_eig"],
                   "naive_chain_min_rel_eig": c["sewing"]["naive_chain_min_rel_eig"],
                   "fullword_chain_min_rel_eig": c["sewing"]["fullword_chain_min_rel_eig"],
                   "graded_gram_min_rel_eig_top": sew_top["graded_gram_min_rel_eig"]},
        "area": {"alpha_local_top": c["area"]["alpha_local_top"],
                 "alpha_local_series": c["area"]["alpha_local_series"],
                 "corner_only_alpha_local_top": c["area"]["corner_only_alpha_local_top"],
                 "subdivision_max_dev_nats": c["area"]["subdivision_max_dev_nats"],
                 "subdivision": c["area"]["subdivision"],
                 "exact_integer_glue_max_abs_diff": c["area"]["exact_integer_glue_max_abs_diff"]},
    }


def digest(s0: dict, s1: dict, s2: dict, s3: dict, s4: dict, ln: dict) -> dict:
    sec = s1["A_secondary_level"]["rows"]
    return {
        "common": dict(s0["gate_fields"]),
        "designs": {kind: design_digest(kind, s1, s2, s3) for kind in C.KINDS},
        "A_secondary_level": {"gg_worst_by_rung": [r["gg_worst_numeric"] for r in sec],
                              "p2_by_rung": [r["p2"] for r in sec],
                              "slope": slope([r["gg_worst_numeric"] for r in sec])},
        "matter": s3["matter"],
        "theorem_a_3d": dict(s4["summary"]),
        "theorem_a_hopf_trace": s4["hopf_trace_diagnostic"],
        "lean": {"theorems": ln["theorem_count"], "mutations_killed": ln["mutations_killed"],
                 "mutations_total": ln["mutations_total"], "axioms_used": ln["axioms_used"],
                 "axioms_clean": ln["axioms_clean"], "pass": ln["pass"]},
    }


def main() -> dict:
    s0 = C.read_json(C.RESULTS / "s0_baseline.json")
    s1 = C.read_json(C.RESULTS / "s1_hopf_comm15.json")
    s2 = C.read_json(C.RESULTS / "s2_unitarity.json")
    s3 = C.read_json(C.RESULTS / "s3_chirality_sewing_area.json")
    s4 = C.read_json(C.RESULTS / "s4_theorem_a_3d.json")
    ln = C.read_json(C.RESULTS / "lean_status.json")
    summary = build_summary(s0, s1, s2, s3, s4, ln)
    C.write_json(C.RESULTS / "summary.json", summary)
    out = V.reduce(summary)
    expected = DESIGN["predictions_preregistered"]["expected_label"]
    clean = V.validate(C.read_json(C.RESULTS / "summary.json"))
    tha_ok = V.theorem_a_ok(clean["theorem_a_3d"])
    b1_flags = V.design_flags(V._design_block(design_block("B1", s1, s2, s3), "B1"), tha_ok)
    record = {
        "label": out["label"], "flags": out["flags"], "reason": out["reason"],
        "expected_label": expected, "matches_preregistered": out["label"] == expected,
        "summary_sha256": C.sha256_file(C.RESULTS / "summary.json"),
        "diagnostic_B1_flags_not_gating": b1_flags,
        "digest": digest(s0, s1, s2, s3, s4, ln),
    }
    C.write_json(C.RESULTS / "verdict.json", record)
    f = out["flags"]
    C.record_decision("S5", f"verdict {out['label']}",
                      "frozen verdict.reduce applied to results/summary.json; no threshold or rule is set here",
                      f"CONSTRUCTIVE_A={f.get('CONSTRUCTIVE_A')}; CONSTRUCTIVE_B={f.get('CONSTRUCTIVE_B')}; "
                      f"UV_UNITARY_A={f.get('UV_UNITARY_A')}; UV_UNITARY_B={f.get('UV_UNITARY_B')}; "
                      f"IR_UNITARY_A={f.get('IR_UNITARY_A')}; IR_UNITARY_B={f.get('IR_UNITARY_B')}; "
                      f"NOGO_EXACT={f.get('NOGO_EXACT')}; LEAN_OK={f.get('LEAN_OK')}; "
                      f"matches preregistered={record['matches_preregistered']}")
    return record


if __name__ == "__main__":
    res = main()
    print(res["label"], res["reason"])
    print({k: v for k, v in res["flags"].items()})
    print("B1 (not gating)", res["diagnostic_B1_flags_not_gating"])
