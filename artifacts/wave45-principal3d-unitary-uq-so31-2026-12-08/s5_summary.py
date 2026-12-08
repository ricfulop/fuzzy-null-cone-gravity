"""Stage 5: assemble the summary consumed by the frozen reducer and apply verdict.reduce.

Reads results/s0..s4 and results/lean_status.json; writes results/summary.json (exactly the reducer input) and
results/verdict.json (the reducer output, the comparison with the preregistered predictions and a digest of the
diagnostics that the report quotes). No threshold or label rule lives here.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))

import common as C  # noqa: E402
import verdict as V  # noqa: E402

UNI_KEYS = V.RUNG_SERIES["unitarity"] + ("herm_exact_zero",)
COMM_KEYS = V.RUNG_SERIES["comm15"] + ("asymptotic_single_rel_top", "asymptotic_two_rel_top")
HOPF_KEYS = V.RUNG_SERIES["hopf"] + ("coassociativity_max", "noncocommutative_min")


def slope(values: list):
    s = V.scaling_slope([float(v) for v in values])
    return s if math.isfinite(s) else None


def design_block(d: str, s1: dict, s2: dict, s3: dict, s4: dict) -> dict:
    return {
        "unitarity": {k: s1["designs"][d]["unitarity"][k] for k in UNI_KEYS},
        "comm15": {k: s1["designs"][d]["comm15"][k] for k in COMM_KEYS},
        "hopf": {k: s2["designs"][d]["hopf"][k] for k in HOPF_KEYS},
        "chirality": dict(s3["designs"][d]["chirality"]["gated"]),
        "sewing": dict(s3["designs"][d]["sewing"]["gated"]),
        "area": dict(s3["designs"][d]["area"]["gated"]),
        "theorem_a": dict(s4["designs"][d]["gated"]),
    }


def build_summary(s0: dict, s1: dict, s2: dict, s3: dict, s4: dict, ln: dict) -> dict:
    return {
        "common": dict(s0["common_summary"]),
        "lean": {"errors": ln["errors"], "warnings": ln["warnings"], "sorry": ln["sorry_count"],
                 "theorems": ln["theorem_count"], "mutations_total": ln["mutations_total"],
                 "mutations_killed": ln["mutations_killed"], "nogo_theorems": len(ln["nogo_theorems"])},
        "uv_edge_B": {"edge_law_residual_max": s1["uv_edge_B"]["edge_law_residual_max"],
                      "edge_norm_by_rung": list(s1["uv_edge_B"]["edge_norm_by_rung"])},
        "designs": {d: design_block(d, s1, s2, s3, s4) for d in V.DESIGNS},
    }


def series_max(block: dict, keys) -> float:
    return max(max(block[k]) for k in keys)


def predictions(summary: dict, s1: dict, s2: dict, s3: dict, s4: dict) -> dict:
    """Each preregistered prediction of design_gate.json checked against the measured values (not gating)."""
    a, b = summary["designs"]["A"], summary["designs"]["B"]
    herm_keys = ("single_herm_by_rung", "two_herm_by_rung", "ir_boost_single_by_rung", "ir_boost_two_by_rung")
    a_herm = series_max(a["unitarity"], herm_keys)
    b_herm = series_max(b["unitarity"], herm_keys)
    spectral = max(series_max(a["unitarity"], ("ir_spectral_lb_by_rung",)),
                   series_max(b["unitarity"], ("ir_spectral_lb_by_rung",)))
    s_slope = slope(a["comm15"]["single_worst_by_rung"])
    t_slope = slope(a["comm15"]["two_worst_by_rung"])
    hopf_top = max(a["hopf"][k][-1] for k in ("closure_by_rung", "r_matrix_by_rung", "qybe_by_rung"))
    nonco = s2["designs"]["A"]["noncocommutative_by_rung"]
    nonco_times_p = [v * C.p_of(area) for v, area in zip(nonco, C.AREAS)]
    gap_a = s3["designs"]["A"]["chirality"]["casimir_gap_by_rung"]
    gap_a_p2 = [(1.0 - g) * C.p_of(area) ** 2 for g, area in zip(gap_a, C.AREAS)]
    sew_b_top = s3["designs"]["B"]["sewing"]["rungs"][-1]["charged_gff"]
    th_a, th_b = s4["designs"]["A"], s4["designs"]["B"]
    a1 = s1["a1_diagnostic"]
    checks = {
        "unitarity": {"A_herm_max": a_herm, "B_herm_max": b_herm, "spectral_lb_max_both": spectral,
                      "holds": a_herm <= 1e-13 and b_herm == 0.0 and spectral <= 1e-13},
        "comm15": {"A_single_worst_slope": s_slope, "A_two_worst_slope": t_slope,
                   "B_exact_pairs_max": series_max(b["comm15"], ("exact_pairs_single_by_rung",
                                                                 "exact_pairs_two_by_rung")),
                   "B_edge_law_residual_max": summary["uv_edge_B"]["edge_law_residual_max"],
                   "holds": (s_slope is not None and t_slope is not None and abs(s_slope + 2.0) <= 0.05
                             and abs(t_slope + 2.0) <= 0.05)},
        "hopf": {"A_top_closure_r_qybe_max": hopf_top, "A_coassociativity_max": a["hopf"]["coassociativity_max"],
                 "A_star_compat_max": max(a["hopf"]["star_compat_by_rung"]),
                 "A_noncocommutative_times_p": nonco_times_p,
                 "B_noncocommutative_min": b["hopf"]["noncocommutative_min"],
                 "holds": (hopf_top <= 1e-10 and a["hopf"]["coassociativity_max"] <= 1e-12
                           and max(a["hopf"]["star_compat_by_rung"]) <= 1e-12 and min(nonco) > 0.0
                           and b["hopf"]["noncocommutative_min"] == 0.0)},
        "a1_diagnostic": {"slope_top": a1["slope_top"], "single_herm_max": a1["single_herm_max"],
                          "holds": abs(a1["slope_top"] + 1.0) <= 0.05 and a1["single_herm_max"] <= 1e-13},
        "chirality": {"A_one_minus_gap_times_p2": gap_a_p2, "B_gap_min": b["chirality"]["casimir_gap_min"],
                      "holds": (a["chirality"]["mirror_components_total"] == 0
                                and b["chirality"]["mirror_components_total"] == 0
                                and b["chirality"]["casimir_gap_min"] == 1.0
                                and max(gap_a_p2) <= 10.0 and a["chirality"]["anomaly_sums_zero"])},
        # The stored B norm carries 12 significant digits, so it sits within 5e-12 of 5/3; the exactness test
        # itself uses the relative errors that stage 3 computed before rounding.
        "sewing": {"B_charged_norm_top": sew_b_top["norm"], "A_charged_norm_rel_err":
                   a["sewing"]["charged_gff_norm_rel_err"],
                   "B_charged_norm_rel_err": b["sewing"]["charged_gff_norm_rel_err"],
                   "holds": (a["sewing"]["outgoing_ghosts_total"] == 0 and b["sewing"]["outgoing_ghosts_total"] == 0
                             and a["sewing"]["charged_gff_norm_rel_err"] <= 1e-12
                             and b["sewing"]["charged_gff_norm_rel_err"] <= 1e-12
                             and abs(sew_b_top["norm"] - 5.0 / 3.0) <= 5e-12
                             and a["sewing"]["inherited_prediction_mismatches"] == 0
                             and b["sewing"]["inherited_prediction_mismatches"] == 0)},
        "area": {"alpha_local_top": a["area"]["alpha_local_top"],
                 "holds": abs(a["area"]["alpha_local_top"] - 0.9956) <= 1e-3},
        "theorem_a": {"A_identity_max": a["theorem_a"]["identity_residual_max"],
                      "B_identity_max": b["theorem_a"]["identity_residual_max"],
                      "B_direction_spread": b["theorem_a"]["direction_spread_max"],
                      "B_top_shell_weight_min": th_b["top_shell_weight_min_bw"],
                      "holds": (a["theorem_a"]["identity_residual_max"] <= 1e-9
                                and b["theorem_a"]["identity_residual_max"] <= 1e-9
                                and b["theorem_a"]["direction_spread_max"] <= 1e-8
                                and th_a["min_d_over_l"] >= 1.0 and th_b["min_d_over_l"] >= 1.0)},
    }
    checks["all_hold"] = all(v["holds"] for v in checks.values() if isinstance(v, dict))
    return checks


def digest(s0: dict, s1: dict, s2: dict, s3: dict, s4: dict, ln: dict) -> dict:
    out = {"designs": {}}
    for d in V.DESIGNS:
        d1, d2, d3, d4 = s1["designs"][d], s2["designs"][d], s3["designs"][d], s4["designs"][d]
        top = d1["single_rungs"][-1]
        out["designs"][d] = {
            "single_full_truncation_worst_by_rung": d1["single_full_truncation_worst_by_rung"],
            "single_top_particles": {name: {"j_max": row["j_max"], "full_worst": row["full_worst"],
                                            "ir_boost": row["ir_boost"], "dim": row["dim"]}
                                     for name, row in top["particles"].items()},
            "noncocommutative_by_rung": d2["noncocommutative_by_rung"],
            "r_unitarity_diagnostic": d2["r_unitarity_diagnostic"],
            "casimir_gap_by_rung": d3["chirality"]["casimir_gap_by_rung"],
            "centrality_n2_by_rung": d3["chirality"]["centrality_n2_by_rung"],
            "charged_gff_top": d3["sewing"]["rungs"][-1]["charged_gff"],
            "charged_gff_p34": d3["sewing"]["rungs"][0]["charged_gff"],
            "inherited_negative_definite_f_sectors": d3["sewing"]["rungs"][-1]["inherited_negative_definite_f_sectors"],
            "alpha_local_series": d3["area"]["alpha_local_series"],
            "area_top": {k: d3["area"]["rows"][-1][k] for k in ("area", "N_cell", "S_tot", "D_gg", "dim_g")},
            "theorem_a": {k: d4[k] for k in ("instances", "min_d_over_l", "transverse_margin_min",
                                             "top_shell_weight_min_bw", "top_shell_weight_max_bw")},
            "theorem_a_direction_spread_max": d4["gated"]["direction_spread_max"],
        }
    out["a1_diagnostic"] = {k: s1["a1_diagnostic"][k] for k in ("slope_top", "single_herm_max",
                                                                "single_star_residual_max", "two_herm_ir_by_rung")}
    out["w44_reference"] = s1["w44_reference"]
    out["w44_floor"] = s0["w44_floor"]["floors"]
    out["uv_edge_B"] = {"edge_norm_by_rung": s1["uv_edge_B"]["edge_norm_by_rung"],
                        "edge_law_residual_max": s1["uv_edge_B"]["edge_law_residual_max"]}
    out["lean"] = {"theorems": ln["theorem_count"], "nogo_theorems": ln["nogo_theorems"],
                   "mutations_killed": ln["mutations_killed"], "mutations_total": ln["mutations_total"],
                   "axioms_used": ln["axioms_used"], "axiom_free_theorems": ln["axiom_free_theorems"],
                   "axioms_clean": ln["axioms_clean"], "pass": ln["pass"]}
    return out


def main() -> dict:
    s0 = C.read_json(C.RESULTS / "s0_baseline.json")
    s1 = C.read_json(C.RESULTS / "s1_unitarity_comm15.json")
    s2 = C.read_json(C.RESULTS / "s2_hopf.json")
    s3 = C.read_json(C.RESULTS / "s3_chirality_sewing_area.json")
    s4 = C.read_json(C.RESULTS / "s4_theorem_a.json")
    ln = C.read_json(C.RESULTS / "lean_status.json")
    summary = build_summary(s0, s1, s2, s3, s4, ln)
    C.write_json(C.RESULTS / "summary.json", summary)
    reread = C.read_json(C.RESULTS / "summary.json")
    out = V.reduce(reread)
    expected = V.DESIGN["predictions_preregistered"]["expected_label"]
    record = {
        "label": out["label"], "flags": out["flags"], "reason": out["reason"],
        "expected_label": expected, "matches_preregistered": out["label"] == expected,
        "summary_sha256": C.sha256_file(C.RESULTS / "summary.json"),
        "predictions_check": predictions(reread, s1, s2, s3, s4),
        "digest": digest(s0, s1, s2, s3, s4, ln),
    }
    C.write_json(C.RESULTS / "verdict.json", record)
    f = out["flags"]
    C.record_decision("S5", f"verdict {out['label']}",
                      "frozen verdict.reduce applied to results/summary.json; no threshold or rule is set here",
                      f"CORE_A={f.get('CORE_A')}; CONTROL_B={f.get('CONTROL_B')}; UV_EDGE_B={f.get('UV_EDGE_B')}; "
                      f"SINGLE_A={f.get('SINGLE_A')}; TWO_UNITARY_A={f.get('TWO_UNITARY_A')}; HOPF_A={f.get('HOPF_A')}; "
                      f"CHIRAL_A={f.get('CHIRAL_A')}; SEW_A={f.get('SEW_A')}; AREA_A={f.get('AREA_A')}; "
                      f"THEOREM_A_A={f.get('THEOREM_A_A')}; LEAN_OK={f.get('LEAN_OK')}; "
                      f"NOGO_CERT={f.get('NOGO_CERT')}; matches preregistered={record['matches_preregistered']}; "
                      f"predictions all hold={record['predictions_check']['all_hold']}")
    return record


if __name__ == "__main__":
    res = main()
    print(res["label"], res["reason"])
    print({k: v for k, v in res["flags"].items() if not isinstance(v, dict)})
    print("predictions:", {k: v["holds"] for k, v in res["predictions_check"].items() if isinstance(v, dict)})
