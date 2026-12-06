"""Reproduce every number of the X24D audit and derive all verdicts from grades (erratum 51).

    python3 -B reproduce.py          # writes outputs/results.json, findings.tsv,
                                     # wave24_handoff.json and outputs/run_log.json

Each stage checks the 1-minute load inside this process first (light-load rule, <= 16).
"""
import sys

sys.dont_write_bytecode = True

import time  # noqa: E402
from fractions import Fraction as Q  # noqa: E402
from itertools import product  # noqa: E402
from math import floor, log, pi, sin  # noqa: E402

from common import HERE, OUT, cpu_seconds, dot, dumps, fr, load_guard, read_json, to_jsonable, write_json  # noqa: E402
import d5  # noqa: E402
import envelope_bound  # noqa: E402
import equivariant  # noqa: E402
import geometry_volume  # noqa: E402
import matching as M  # noqa: E402
import running  # noqa: E402
import torsion_analog  # noqa: E402
import verdict as V  # noqa: E402

ALPHA_S, ALPHA_S_SIG = 0.118, 0.0009
MT, MT_SIG = 172.57, 0.29
KAPPA = 0.43242
G4_WORST = 0.5
X24C_BOX = ((Q(-13197, 250), Q(-5977, 125)), (Q(10931, 1000), Q(583, 40)))


def stage_equivariant():
    schoen = equivariant.schoen_data()
    spin = equivariant.spin10_data()
    # F06: scalar relative coefficients c = 1 + (1/|G|) sum_{g != 1} (Re chi(g) - 1) A_g.
    surface_A = {tuple(r["element_P_DP_exponents"]): Q(len(r["fixed_points_in_P2"]), 9)
                 for r in schoen["elements"]}
    coeffs = {}
    for name, row in spin["classes"].items():
        p, q = row["characters"][0]

        def re_chi(m, n):
            return Q(1) if (p * m + q * n) % 3 == 0 else Q(-1, 2)
        # Element P^a (DP)^b acts with character exponent through g1^a g2^b.
        surface = 1 + sum((re_chi(a, b) - 1) * A for (a, b), A in surface_A.items()) / 9
        sphere = 1 + sum((re_chi(m, 0) - 1) * Q(2, 3) for m in (1, 2)) / 3
        coeffs[name] = {"sphere_base": sphere, "surface": surface, "free_cover": Q(1)}
    return {"schoen": schoen, "spin10": spin, "scalar_coefficients": coeffs,
            "split_total_MSSM_minus_SM": equivariant.split_columns()[1]}


def stage_geometry():
    return {"volume_poly": {",".join(map(str, k)): v for k, v in geometry_volume.volume_poly().items()},
            "rays": geometry_volume.rays_and_stability()}


def lp_point(ms, g, a, m, full, splits, **kw):
    t = running.target(ms, g, a, m, **kw)
    vcols = list(full.values())
    sup, _ = M.minmax_support(t, vcols, splits)
    hig, logs = M.minmax_highs(t, vcols, splits)
    return {"MS_GeV": ms, "g_str": g, "alpha_s": a, "mt_GeV": m, "options": kw, "t": t,
            "P": running.projection(t), "minmax": sup, "minmax_highs": hig,
            "solver_gap": abs(sup - hig), "logs_at_optimum": dict(zip(full, logs))}


def stage_matching():
    cls, full, splits = M.columns()
    central = [{"MS_GeV": ms, "offsets": running.run(ms, 0.7, ALPHA_S, MT)["offsets"]}
               for ms in (1e10, 1e11, 1e12)]
    legacy = [lp_point(1e11, g, ALPHA_S, MT, full, splits) for g in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2)]
    legacy += [lp_point(1e11, 0.7, ALPHA_S + i * ALPHA_S_SIG, MT + j * MT_SIG, full, splits)
               for i, j in ((-1, 0), (1, 0), (0, -1), (0, 1))]
    legacy += [lp_point(1e11, 0.7, ALPHA_S, MT, full, splits, route="top"),
               lp_point(1e11, 0.7, ALPHA_S, MT, full, splits, tan_beta=3.0)]
    grid = [lp_point(ms, g, a, m, full, splits) for ms, g, a, m in product(
        (1e10, 1e11, 1e12), (0.5, 0.7, 1.2), (ALPHA_S - ALPHA_S_SIG, ALPHA_S, ALPHA_S + ALPHA_S_SIG),
        (MT - MT_SIG, MT, MT + MT_SIG))]
    legacy_min = min(legacy, key=lambda r: r["minmax"])
    grid_min = min(grid, key=lambda r: r["minmax"])
    in_box = all(lo <= x <= hi for r in grid for x, (lo, hi) in zip(r["t"], M.GRID_BOX))
    # Dense projection scan (route mz) and the top-boundary route.
    dense = []
    for e, g, a, m in product([10 + 0.25 * k for k in range(9)], (0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2),
                              (ALPHA_S - ALPHA_S_SIG, ALPHA_S, ALPHA_S + ALPHA_S_SIG),
                              (MT - MT_SIG, MT, MT + MT_SIG)):
        dense.append(running.projection(running.target(10 ** e, g, a, m)))
    top = [running.projection(running.target(10 ** e, g, a, m, route="top")) for e, g, a, m in product(
        (10, 11, 12), (0.5, 0.7, 1.2), (ALPHA_S - ALPHA_S_SIG, ALPHA_S + ALPHA_S_SIG),
        (MT - MT_SIG, MT + MT_SIG))]
    # 22B legacy LP (F22) and single-pattern LPs at the joint-grid minimum.
    t_leg = legacy_min["t"]
    trip = [full["TrHu"], full["TrHd"]]
    xy_22b = M.pattern_demand(t_leg, cls["XY"], splits, triplets=trip)
    t_min = grid_min["t"]
    common = tuple(sum(cls[k][i] for k in cls) for i in range(2))
    patterns = {
        "common_no_triplets": M.pattern_demand(t_min, common, splits),
        "common_free_triplets": M.pattern_demand(t_min, common, splits, triplets=trip),
        "XY_only": M.pattern_demand(t_min, cls["XY"], splits),
        "U3_only": M.pattern_demand(t_min, cls["U3"], splits),
        "WR_only": M.pattern_demand(t_min, cls["WR"], splits),
        "XpYp_only": M.pattern_demand(t_min, cls["XpYp"], splits),
    }
    return {
        "central_offsets": central,
        "rk4_step_check": [a - b for a, b in zip(running.run(1e11, 0.5, ALPHA_S, MT, steps=600)["offsets"],
                                                 running.run(1e11, 0.5, ALPHA_S, MT, steps=2400)["offsets"])],
        "legacy": legacy, "legacy_min": legacy_min, "grid": grid, "grid_min": grid_min,
        "grid_points": len(grid), "grid_inside_box": in_box,
        "max_solver_gap": max(r["solver_gap"] for r in legacy + grid),
        "dense_P_min": min(dense), "dense_points": len(dense),
        "top_route_P_min": min(top), "top_route_points": len(top),
        "legacy_22B_lXY": xy_22b,
        "pattern_demands_at_grid_min": {k: (v if v != float("inf") else "infeasible") for k, v in patterns.items()},
    }


def stage_certificates():
    cert = M.exact_certificates()
    box_min = sum(min(a * lo, a * hi) for a, (lo, hi) in zip(M.Y_SEP, X24C_BOX))
    farkas = (box_min - cert["split_support"]) / cert["projections"]["XY"]
    env = envelope_bound.projected_lower_bound()
    assert env["certified_89_over_2"]
    return {"exact": cert, "x24c_box_projection_min": box_min, "farkas_22B_lXY": farkas,
            "envelope": env}


def supplies(gs, g4=G4_WORST):
    volume = 4 * pi * gs * gs / (g4 * g4)
    return {
        "g_s": gs, "g4": g4, "volume_budget": volume,
        "real_1D_single_arm": M.supply(KAPPA, g4, gs, 1),
        "complex_1D_flat": M.supply(KAPPA, g4, gs, 2),
        "multi_arm": M.multi_arm_supply(KAPPA, volume),
        "two_real_1D_arms": 2 * log(KAPPA * pi * (volume / 2) / sin(pi / 3)),
        "adjoint_kahler_common_shift": log(volume) / 6,
        "powerlaw_capacity_projection": float(Q(36, 5)) * (2 * pi / 9) * volume,
    }


def stage_patterns(cert):
    lemma = M.pattern_lemma()
    single = cert["exact"]["single_pattern_min_log"]
    need_proj = cert["exact"]["needed_after_splits"]
    sup = {"design_gate_gs_le_1": supplies(1.0), "control_24A_gs_le_0p3": supplies(0.3),
           "sensitivity_gs_2": supplies(2.0), "reference_g4_0p7_gs1": supplies(1.0, 0.7)}
    ratio = {
        "X24C_ratio_minmax_over_flat": 3.1709955784 / M.supply(KAPPA, 0.7, 1.0, 2),
        "common_demand_over_flat_reference": float(single["common"]) / M.supply(KAPPA, 0.7, 1.0, 2),
        "common_demand_over_adjoint_kahler_gs1": float(single["common"]) / (log(16 * pi) / 6),
    }
    return {"lemma": lemma, "single_pattern_min_log": single, "needed_projection": need_proj,
            "supplies": sup, "x24c_ratio": ratio, "triplets": d5.triplet_coupling()}


def mechanism_grades(scope_supply, cert, lemma):
    need = float(cert["exact"]["single_pattern_min_log"]["common"])
    need_proj = float(cert["exact"]["needed_after_splits"])
    return {
        "adjoint_kahler": "EXCLUDED_CERTIFIED" if cert["exact"]["adjoint_deficit"] > 0 else "OPEN",
        "vector_powerlaw": "EXCLUDED_HEURISTIC" if lemma["max_vector_powerlaw_projection"] <= 0 else "OPEN",
        "single_region_log": "EXCLUDED_HEURISTIC" if scope_supply["real_1D_single_arm"] < need else "OPEN",
        "multi_region_log": "EXCLUDED_HEURISTIC" if scope_supply["multi_arm"]["best_total_log"] < need else "OPEN",
        "matter_towers": "EXCLUDED_HEURISTIC" if scope_supply["powerlaw_capacity_projection"] < need_proj else "OPEN",
        "complex_structure_constants": ("EXCLUDED_HEURISTIC" if scope_supply["powerlaw_capacity_projection"]
                                        < need_proj else "OPEN"),
        "string_remainder": "OPEN",
    }


def stage_verdicts(cert, pat):
    grades = read_json(HERE / "grades.json")
    findings = grades["findings_24d"] + grades["audit_findings"]
    scopes = {name: mechanism_grades(pat["supplies"][name], cert, pat["lemma"])
              for name in ("design_gate_gs_le_1", "control_24A_gs_le_0p3")}
    decision = V.decide(scopes, grades["law_parts"], grades["pilot"], findings)
    return {"mechanism_grades": scopes, "decision": decision,
            "tally_24d_only": V.tally(grades["findings_24d"]),
            "tally_audit_only": V.tally(grades["audit_findings"])}


def run():
    log_rows = []
    results = {}
    for name, fn in (("equivariant", stage_equivariant), ("geometry", stage_geometry),
                     ("matching", stage_matching), ("certificates", stage_certificates)):
        guard = load_guard()
        c0, w0 = cpu_seconds(), time.time()
        results[name] = fn()
        log_rows.append({"stage": name, **guard, "cpu_s": cpu_seconds() - c0, "wall_s": time.time() - w0})
    guard = load_guard()
    c0 = cpu_seconds()
    results["patterns"] = stage_patterns(results["certificates"])
    results["torsion_analog"] = torsion_analog.table()
    results["dkl_control"] = torsion_analog.dkl_control()
    results["d5"] = {"screen": d5.charge_screen(), "counts": d5.flavour_counts(), "caps": d5.caps()}
    results["verdicts"] = stage_verdicts(results["certificates"], results["patterns"])
    log_rows.append({"stage": "patterns_torsion_d5_verdicts", **guard, "cpu_s": cpu_seconds() - c0})
    return to_jsonable(results), log_rows


def build_handoff(res):
    d = res["verdicts"]["decision"]
    m = res["matching"]
    c = res["certificates"]
    p = res["patterns"]
    sp = res["equivariant"]["spin10"]
    return {
        "audit": "X24D", "audited_track": "24D", "audited_commit": "8c59db6a7bffa1d39259aa48a05de15ac41808be",
        "base": "35f67a9beda43ede9f3e26620517ffbb4a975e1b", "vacuum": "BHOP",
        "verdicts": {
            "adjoint_volume_law_F12_F14": d["adjoint_law"],
            "bhop_m02_gauge_gate": d["gauge_primary"],
            "gauge_gate_by_scope": d["gauge_by_scope"],
            "open_mechanisms_by_scope": d["open_mechanisms_by_scope"],
            "recommendation": d["recommendation"],
            "recommendation_text": "HOLD BHOP with no further compute until a C1 result reopens it",
            "recommended_cost": {"local_core_hours": 0, "remote_USD": 0},
        },
        "severity_tally": d["tally"],
        "gauge_numbers": {
            "fixed_scale_minmax_LP": m["legacy_min"]["minmax"],
            "joint_grid_minmax_LP": m["grid_min"]["minmax"],
            "joint_grid_argmin": [m["grid_min"][k] for k in ("MS_GeV", "g_str", "alpha_s", "mt_GeV")],
            "grid_points": m["grid_points"],
            "projected_grid_lower": c["exact"]["grid_box_lower"],
            "projected_envelope_lower_certified": "89/2",
            "own_envelope_bound_floor_1e-6": floor(c["envelope"]["P_lower_float"] * 1e6) / 1e6,
            "uniform_upper": c["exact"]["uniform_upper"],
            "adjoint_growth_upper": c["exact"]["adjoint_growth_upper"],
            "adjoint_deficit": c["exact"]["adjoint_deficit"],
            "farkas_22B_lXY": c["farkas_22B_lXY"],
            "single_pattern_min_log": p["single_pattern_min_log"],
            "vector_powerlaw_projection_by_H": [r["vector_powerlaw_projection_per_unit"] for r in p["lemma"]["rows"]],
            "real_1D_supply_gs1_g4_0p5": p["supplies"]["design_gate_gs_le_1"]["real_1D_single_arm"],
            "multi_arm_best_gs1": p["supplies"]["design_gate_gs_le_1"]["multi_arm"]["best_total_log"],
            "multi_arm_best_arms_gs1": p["supplies"]["design_gate_gs_le_1"]["multi_arm"]["arms"],
            "two_arms_gs1": p["supplies"]["design_gate_gs_le_1"]["two_real_1D_arms"],
            "multi_arm_best_gs0p3": p["supplies"]["control_24A_gs_le_0p3"]["multi_arm"]["best_total_log"],
            "pattern_LP_at_grid_min": m["pattern_demands_at_grid_min"],
            "dense_projection_min": m["dense_P_min"],
            "top_route_projection_min": m["top_route_P_min"],
            "x24c_ratio_status": "superseded",
            "elliptic_short_twist_slope": res["torsion_analog"]["short_twist_slope_per_tau2"],
        },
        "equivariance": {
            "free_action": res["equivariant"]["schoen"]["free"],
            "eq111_printed_preserves_B": res["equivariant"]["schoen"]["eq111_printed_preserves_B"],
            "broken_T": sp["broken_T"], "broken_roots": sp["broken_roots"],
            "characters": {k: v["characters"] for k, v in sp["classes"].items()},
            "v_columns": {k: v["v_minus3T"] for k, v in sp["classes"].items()},
            "harmonic_triplets": [sp["ten_sector_modes"][k]["paired_with_inverse"] for k in ("T", "Tbar")],
            "max_ray_slope": res["geometry"]["rays"]["max_slope_all"],
        },
        "d5": {"counts": [res["d5"]["counts"]["QQQL"], res["d5"]["counts"]["ucucdcec"]],
               "e_pi_caps": [r["e_pi"] for r in res["d5"]["caps"]],
               "nu_K_caps": [r["nu_K"] for r in res["d5"]["caps"]],
               "triplet_kernel_equals_U3_kernel": p["triplets"]["class_with_same_kernel"] == ["U3"]},
        "next_if_reopened": {
            "trigger": "A C1 result that reopens BHOP at g_s <= 1 with a controlled degeneration, or X24A overturning 24A's gravitino floor.",
            "first_step": "Analytic, about 0 core-hours: restrict V and wedge^2 V to the cross-section of the chosen degeneration and count light matter towers per Wilson sector (sign of the matter projection).",
            "pilot_8_16_core_hours": "not recommended as specified (F20)",
        },
        "remote_spend_USD": 0,
        "files": ["report.md", "findings.tsv", "decisions.tsv", "wave24_handoff.json", "outputs/results.json",
                  "AuditX24D.lean", "lean_results.json"],
    }


def findings_tsv(res):
    grades = read_json(HERE / "grades.json")
    lines = ["id\tsource\tgrade\tbasis\tsummary"]
    for row in grades["findings_24d"]:
        lines.append(f"{row['id']}\t24D\t{row['grade']}\t{row['basis']}\t{row['summary']}")
    for row in grades["audit_findings"]:
        lines.append(f"{row['id']}\tX24D\t{row['grade']}\t{row['basis']}\t{row['summary']}")
    return "\n".join(lines) + "\n"


def main():
    res, log_rows = run()
    write_json(OUT / "results.json", res)
    write_json(HERE / "wave24_handoff.json", build_handoff(res))
    with open(HERE / "findings.tsv", "w", encoding="utf-8") as handle:
        handle.write(findings_tsv(res))
    write_json(OUT / "run_log.json", {"stages": log_rows, "total_cpu_s": sum(r["cpu_s"] for r in log_rows)})
    d = res["verdicts"]["decision"]
    print(d["gauge_by_scope"], d["adjoint_law"], d["recommendation"], d["tally"])


if __name__ == "__main__":
    main()
