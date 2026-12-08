"""Stage 5: assemble the summary consumed by the frozen reducer and apply verdict.reduce.

Reads results/s0..s4 and results/lean_status.json; writes results/summary.json (exactly the reducer input)
and results/verdict.json (the reducer output, the preregistered comparison and a digest of the diagnostics
that the report quotes). No threshold or rule lives here.
"""
from __future__ import annotations

import json
import math

import common as C  # noqa: E402
import verdict as V

DESIGN = json.loads((C.HERE / "design_gate.json").read_text(encoding="utf-8"))


def slope(values: list):
    s = V.scaling_slope([float(v) for v in values])
    return s if math.isfinite(s) else None


def build_summary(s0: dict, s1: dict, s2: dict, s3: dict, s4: dict, ln: dict) -> dict:
    g2 = s2["gate_fields"]
    return {
        "common": {
            "inv2_probe_closed_form_max_abs": s0["inv2_probe_closed_form_max_abs"],
            "construction_validity_max_rel": max(s0["construction_validity_max_rel"],
                                                 s1["construction_validity_max_rel"]),
            "inv3_euclidean_root_abs_err": s0["inv3_euclidean_root_abs_err"],
        },
        "lean": {"errors": ln["errors"], "warnings": ln["warnings"], "sorry": ln["sorry_count"],
                 "theorems": ln["theorem_count"], "mutations_total": ln["mutations_total"],
                 "mutations_killed": ln["mutations_killed"]},
        "b1": {
            "hopf": dict(s1["gate_fields"]),
            "sewing": {k: g2[k] for k in ("graded_ghosts_total", "graded_chain_min_rel_eig",
                                          "mixed_graded_ghosts_total", "f_orth_max_dev",
                                          "koszul_identity_residual_max")},
            "area": {k: g2[k] for k in ("alpha_local_top", "subdivision_max_dev_nats")},
            "theorem_a": dict(s3["gate_fields"]),
        },
        "b2": dict(s4["gate_fields"]),
    }


def digest(s1: dict, s2: dict, s3: dict, s4: dict, ln: dict) -> dict:
    rows = s1["rows"]
    top = rows[-1]
    series = {key: [r[key] for r in rows] for key in ("H_probe", "H_ir", "H_gf", "U_probe", "U_ir", "G_probe", "G_ir",
                                                       "H_probe_secondary", "H_ir_secondary", "first_action_delta",
                                                       "naive_hermiticity_defect")}
    b4 = s4["rows"]
    unit_h = [r["unitary_horizon_map"] for r in b4]
    first_tachyon = next((r["area"] for r, u in zip(b4, unit_h) if u["W_prime"] > 1.0), None)
    braid = s1["braiding"]
    return {
        "b1_hopf": {
            "top_area": top["area"], "top_p": top["p"], "top_p_secondary": top["p2"],
            "top_values": {key: vals[-1] for key, vals in series.items()},
            "slopes_top4": {key: slope(vals) for key, vals in series.items()},
            "scaling_ratio_probe_top": top["scaling_ratio_probe"],
            "scaling_ratio_gf_top": top["scaling_ratio_gf"],
            "unbraided_closure_min": s1["diagnostics"]["unbraided_closure_min"],
            "unbraided_closure_max": s1["diagnostics"]["unbraided_closure_max"],
            "qgn_nonclosure": [g["nonclosure_rel"] for g in s1["g_nonclosure"]],
            "r_matrix_intertwining_rel": s1["validity"]["r_matrix_intertwining_rel"],
            "full_hopf_top": {k: top["full_hopf"][k] for k in ("M_star", "N_M_star", "N_M_star_minus_1",
                                                                 "q_2M_star", "certificate")},
            "physical_gg_top": {k: top["physical_gg"][k] for k in ("components", "dim", "lowest_2M", "highest_2M",
                                                                     "shapovalov_positive", "null_after_top")},
            "physical_gf_top": {k: top["physical_gf"][k] for k in ("components", "dim", "lowest_2M", "highest_2M",
                                                                     "shapovalov_positive", "null_after_top")},
            "braiding_p_times_dev": [{"p": b["p"],
                                      "gg_n0": b["gg"][0]["p_times_dev"], "ff_n0": b["ff"][0]["p_times_dev"],
                                      "gf_monodromy_n0": b["gf_monodromy"][0]["p_times_dev"],
                                      "ff_n0_lambda_re": b["ff"][0]["lambda_re"]} for b in braid],
        },
        "b1_sewing": {
            "naive_ghosts_per_area": s2["diagnostics"]["naive_ghosts_per_area"][-1],
            "mixed_naive_ghosts_per_area": s2["diagnostics"]["mixed_naive_ghosts_per_area"][-1],
            "bosonic_ghosts_per_area": s2["diagnostics"]["bosonic_ghosts_per_area"][-1],
            "naive_chain_min_rel_eig": s2["diagnostics"]["naive_chain_min_rel_eig"],
            "mixed_dims": s2["diagnostics"]["mixed_dims"],
            "alpha_local_series": s2["alpha_local_series"],
            "corner_only_alpha_local_top": s2["corner_only_alpha_local_top"],
            "fermion_ungraded_subdivision_max_dev_nats": s2["subdivision"]["fermion_ungraded_max_dev_nats"],
            "fermion_graded_subdivision_max_dev_nats": s2["subdivision"]["fermion_graded_max_dev_nats"],
        },
        "b1_theorem_a": {
            "rungs": len(s3["rungs"]), "empty_sectors": s3["empty_sectors"],
            "H_min_l_minus_floor": s3["diagnostics"]["H_min_l_minus_floor"],
            "U_min_l_minus_kappa_tot": s3["diagnostics"]["U_min_l_minus_kappa_tot"],
            "min_k_minus_l": s3["diagnostics"]["min_k_minus_l"],
        },
        "b2": {
            "ghost_count_by_rung": s4["gate_fields"]["ghost_count_by_rung"],
            "ir_log_slope_ratio_by_rung": [r["ir_log_slope_ratio"] for r in b4],
            "lowest_ghost_over_t1_top": b4[-1]["lowest_ghost"] / b4[-1]["t_1"],
            "highest_ghost_over_tmax_top": b4[-1]["highest_ghost"] / b4[-1]["t_max"],
            "residue_sum_top": b4[-1]["residue_sum"], "sum_rule_target_top": b4[-1]["sum_rule_target"],
            "task_W_prime": s4["diagnostics"]["task_W_prime"],
            "horizon_W_prime": s4["diagnostics"]["horizon_W_prime"],
            "horizon_first_tachyon_area": first_tachyon,
            "inv3_windings": s4["diagnostics"]["inv3_windings"],
            "uhp_windings": s4["diagnostics"]["uhp_windings"],
            "angular_bilinear_dev_max": s4["diagnostics"]["angular_bilinear_dev_max"],
            "angular_naive_dev_max": s4["gate_fields"]["angular_channel_weight_dev_max"],
        },
        "lean": {"theorems": ln["theorem_count"], "mutations_killed": ln["mutations_killed"],
                 "mutations_total": ln["mutations_total"], "axioms_used": ln["axioms_used"],
                 "axioms_clean": ln["axioms_clean"], "pass": ln["pass"]},
    }


def main() -> dict:
    s0 = C.read_json(C.RESULTS / "s0_baseline.json")
    s1 = C.read_json(C.RESULTS / "s1_b1_hopf.json")
    s2 = C.read_json(C.RESULTS / "s2_b1_sewing_area.json")
    s3 = C.read_json(C.RESULTS / "s3_b1_theorem_a.json")
    s4 = C.read_json(C.RESULTS / "s4_b2_spectral.json")
    ln = C.read_json(C.RESULTS / "lean_status.json")
    summary = build_summary(s0, s1, s2, s3, s4, ln)
    C.write_json(C.RESULTS / "summary.json", summary)
    out = V.reduce(summary)
    expected = DESIGN["predictions_preregistered"]["expected_label"]
    record = {
        "label": out["label"], "labels": out["labels"], "flags": out["flags"], "reason": out["reason"],
        "expected_label": expected, "matches_preregistered": out["label"] == expected,
        "summary_sha256": C.sha256_file(C.RESULTS / "summary.json"),
        "digest": digest(s1, s2, s3, s4, ln),
    }
    C.write_json(C.RESULTS / "verdict.json", record)
    f = out["flags"]
    C.record_decision("S5", f"verdict {out['label']}",
                      "frozen verdict.reduce applied to results/summary.json; no threshold or rule is set here",
                      f"B1_PASS={f.get('B1_PASS')}; B2_PASS={f.get('B2_PASS')}; O1={f.get('O1_B2_INTERLACING')}; "
                      f"O2={f.get('O2_B1_FULL_HOPF')}; O3={f.get('O3_B2_ANGULAR')}; LEAN_OK={f.get('LEAN_OK')}; "
                      f"matches preregistered={record['matches_preregistered']}")
    return record


if __name__ == "__main__":
    res = main()
    print(res["label"])
    print({k: v for k, v in res["flags"].items()})
    print(json.dumps(res["digest"]["b1_hopf"]["slopes_top4"]))
