"""Verify and deterministically check Wave 25 B6 outputs without mutating tracked experiment 43c40da."""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "lean") not in sys.path:
    sys.path.insert(0, str(HERE / "lean"))

from lean_verify import verify_lean  # noqa: E402
from toric_snf import build_trilayer_mirror_geometry, enumerate_effective_mori_curves  # noqa: E402
import run_b6  # noqa: E402
from verdict import compute_verdict  # noqa: E402


def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict:
    out: dict = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        object_pairs_hook=_no_dup_pairs,
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
    )


def verify_committed_outputs() -> dict:
    gate = _strict_load(HERE / "design_gate.json")
    res = _strict_load(HERE / "results" / "b6_results.json")
    lean_doc = _strict_load(HERE / "results" / "lean_status.json")
    handoff = _strict_load(HERE / "wave25_b6_handoff.json")

    assert hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest() == handoff["design_gate_sha256"]
    for key, rel in (
        ("b6_results_json", "results/b6_results.json"),
        ("lean_status_json", "results/lean_status.json"),
        ("figure_png", "figures/b6_trilayer_torsion_racetrack.png"),
        ("figure_pdf", "figures/b6_trilayer_torsion_racetrack.pdf"),
    ):
        assert hashlib.sha256((HERE / rel).read_bytes()).hexdigest() == handoff["pinned_outputs_sha256"][key]

    assert lean_doc["pass"] is True
    fresh_lean = verify_lean(None)
    assert fresh_lean["pass"] is True
    assert fresh_lean["theorems"] == lean_doc["theorems"]
    assert fresh_lean["mutants_killed"] == lean_doc["mutants_killed"] == 5

    b1 = _strict_load(HERE / gate["pinned_inputs"]["b1_to_b2_handoff_json"]["path"])
    b2 = _strict_load(HERE / gate["pinned_inputs"]["b1_handoff_evaluated_json"]["path"])
    b1_by_id = {c["polytope_id"]: c for c in b1["candidates"]}
    b2_by_id = {r["polytope_id"]: r for r in b2["results"]}
    ratio_scan = [float(x) for x in gate["parameters"]["gv_prefactor_ratio_scan"]]
    max_deg = int(gate["parameters"]["mori_combination_max_degree"])
    weak_gs = float(gate["parameters"]["weak_coupling_gs_max"])
    small_w0 = float(gate["parameters"]["small_w0_benchmark_threshold"])

    recomputed = []
    for targ in gate["targets"]:
        pid = targ["polytope_id"]
        ws = b2_by_id[pid]["all_certified_pfv_witnesses"]
        p_samples = [[Fraction(x) for x in w["p"]] for w in ws]
        geom = build_trilayer_mirror_geometry(b1_by_id[pid]["dual_vertices_M"], require_positive_p_samples=p_samples)
        eff = enumerate_effective_mori_curves(geom["mori_generators"], max_deg=max_deg)
        for idx, w in enumerate(ws):
            recomputed.append(run_b6.evaluate_pfv_racetrack(pid, idx, w, geom, eff, ratio_scan, weak_gs, small_w0))

    assert recomputed == res["witness_records"]
    assert handoff["headline"] == res["summary_counts"]
    v = compute_verdict(
        {
            "lean_pass": fresh_lean["pass"],
            "pins_ok": True,
            "total_pfvs_evaluated": len(recomputed),
            "active_racetrack_count": sum(1 for r in recomputed if r["has_active_racetrack_hierarchy"]),
            "all_even_active_racetrack_count": sum(1 for r in recomputed if r["all_even_both"] and r["has_active_racetrack_hierarchy"]),
            "weak_gs_racetrack_count": sum(1 for r in recomputed if r["all_even_both"] and r["passes_weak_gs_and_small_w0"]),
        }
    )
    assert v["overall_verdict"] == handoff["overall_verdict"] == res["overall_verdict"] == "B6-CONDITIONAL-TORSION-HOLD"
    return {"check": "PASS", "overall_verdict": v["overall_verdict"], "records": len(recomputed)}


def rebuild_outputs() -> dict:
    """Offline deterministic rebuild from pinned inputs (0 remote/compute slots)."""
    gate = _strict_load(HERE / "design_gate.json")
    lean_doc = verify_lean(HERE / "results" / "lean_status.json")
    b1 = _strict_load(HERE / gate["pinned_inputs"]["b1_to_b2_handoff_json"]["path"])
    b2 = _strict_load(HERE / gate["pinned_inputs"]["b1_handoff_evaluated_json"]["path"])
    b1_by_id = {c["polytope_id"]: c for c in b1["candidates"]}
    b2_by_id = {r["polytope_id"]: r for r in b2["results"]}
    ratio_scan = [float(x) for x in gate["parameters"]["gv_prefactor_ratio_scan"]]
    max_deg = int(gate["parameters"]["mori_combination_max_degree"])
    weak_gs = float(gate["parameters"]["weak_coupling_gs_max"])
    small_w0 = float(gate["parameters"]["small_w0_benchmark_threshold"])

    poly_summaries = {}
    all_records = []
    for targ in gate["targets"]:
        pid = targ["polytope_id"]
        cand = b1_by_id[pid]
        ws = b2_by_id[pid]["all_certified_pfv_witnesses"]
        p_samples = [[Fraction(x) for x in w["p"]] for w in ws]
        geom = build_trilayer_mirror_geometry(cand["dual_vertices_M"], require_positive_p_samples=p_samples)
        eff = enumerate_effective_mori_curves(geom["mori_generators"], max_deg=max_deg)
        poly_summaries[pid] = {
            "polytope_id": pid,
            "b2_vertex_hash_id": targ["b2_vertex_hash_id"],
            "L_true": targ["L_true"],
            "mirror_lattice_index": geom["mirror_lattice_index"],
            "snf_points": geom["snf_points"],
            "snf_vertices": geom["snf_vertices"],
            "all_points_fourth_coord_even": geom["all_points_fourth_coord_even"],
            "brauer_z2_torsion": geom["mirror_lattice_index"] == 2,
            "mori_generators": geom["mori_generators"],
            "effective_mori_curves_deg_le_3": len(eff),
            "cubic": geom["cubic"],
            "c2": geom["c2"],
            "distinct_integral_phases_observed": geom["distinct_integral_phases_observed"],
            "n_matrix_recomputed_exact": True,
        }
        for idx, w in enumerate(ws):
            all_records.append(run_b6.evaluate_pfv_racetrack(pid, idx, w, geom, eff, ratio_scan, weak_gs, small_w0))

    active_cnt = sum(1 for r in all_records if r["has_active_racetrack_hierarchy"])
    opp_sign_cnt = sum(1 for r in all_records if r["unweighted_opposite_sign_M_dot_q"])
    same_sign_cnt = active_cnt - opp_sign_cnt
    all_even_cnt = sum(1 for r in all_records if r["all_even_both"])
    all_even_race = sum(1 for r in all_records if r["all_even_both"] and r["has_active_racetrack_hierarchy"])
    weak_all_even = sum(1 for r in all_records if r["all_even_both"] and r["passes_weak_gs_and_small_w0"])
    weak_any = sum(1 for r in all_records if r["passes_weak_gs_and_small_w0"])
    weak_opp_sign = sum(1 for r in all_records if r["passes_weak_gs_and_small_w0"] and r["unweighted_opposite_sign_M_dot_q"])
    cancelled_shell_cnt = sum(1 for r in all_records if r["cancelled_nonzero_shells_before_s2_count"] > 0)
    non_double_harmonic_cnt = sum(1 for r in all_records if r["s2_over_s1"] == "3/2")
    max_ds = max(r["delta_s"] for r in all_records)
    best_all_even_w0 = min(
        (r["best_w0_in_rho_scan"] for r in all_records if r["all_even_both"] and r["best_w0_in_rho_scan"] is not None),
        default=None,
    )
    verdict_info = compute_verdict(
        {
            "lean_pass": bool(lean_doc["pass"]),
            "pins_ok": True,
            "total_pfvs_evaluated": len(all_records),
            "active_racetrack_count": active_cnt,
            "all_even_active_racetrack_count": all_even_race,
            "weak_gs_racetrack_count": weak_all_even,
        }
    )
    prior_res = _strict_load(HERE / "results" / "b6_results.json")
    results_doc = {
        "schema": "wave25_b6_results/1",
        "overall_verdict": verdict_info["overall_verdict"],
        "headroom": prior_res["headroom"],
        "pins_ok": True,
        "lean_pass": bool(lean_doc["pass"]),
        "lean_theorems": lean_doc["theorem_count"],
        "lean_mutants_killed": lean_doc["mutants_killed"],
        "polytopes": poly_summaries,
        "summary_counts": {
            "total_pfvs_evaluated": len(all_records),
            "all_even_pfvs": all_even_cnt,
            "mixed_parity_pfvs": len(all_records) - all_even_cnt,
            "geometric_two_shell_hierarchies": active_cnt,
            "opposite_sign_unweighted_hierarchies": opp_sign_cnt,
            "same_sign_unweighted_hierarchies": same_sign_cnt,
            "all_even_active_racetrack_count": all_even_race,
            "weak_gs_all_even_racetrack_count": weak_all_even,
            "weak_gs_any_parity_racetrack_count": weak_any,
            "weak_gs_opposite_sign_unweighted_count": weak_opp_sign,
            "cancelled_nonzero_shells_before_s2_pfvs": cancelled_shell_cnt,
            "genuine_sub_2x_exponential_hierarchies": non_double_harmonic_cnt,
            "max_delta_s": max_ds,
            "best_all_even_w0_est": best_all_even_w0,
        },
        "witness_records": all_records,
    }
    res_path = HERE / "results" / "b6_results.json"
    res_path.write_text(json.dumps(results_doc, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    png_path, pdf_path = run_b6.make_figure(results_doc, HERE / "figures")
    handoff_doc = {
        "schema": "wave25_b6_handoff/1",
        "lane": gate["lane"],
        "overall_verdict": verdict_info["overall_verdict"],
        "scope": verdict_info["scope"],
        "design_gate_sha256": hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest(),
        "headline": results_doc["summary_counts"],
        "lean": {
            "lean_version": lean_doc["lean_version"],
            "theorem_count": lean_doc["theorem_count"],
            "mutants_killed": lean_doc["mutants_killed"],
            "no_classical_choice": lean_doc["checks"]["no_classical_choice"],
        },
        "link4_readiness_slots": {
            "thermal_axiverse_delta_neff": "OPEN_no_reheating_or_light_mode_census",
            "axiverse_fa_and_superradiance": "OPEN_no_stabilized_tau_a_or_exact_HKTY_GV",
            "proton_decay_C4": "OPEN_local_GUT_unbroken",
            "short_range_gravity": "OPEN_no_stabilized_KK_scale",
        },
        "pinned_outputs_sha256": {
            "b6_results_json": hashlib.sha256(res_path.read_bytes()).hexdigest(),
            "lean_status_json": hashlib.sha256((HERE / "results" / "lean_status.json").read_bytes()).hexdigest(),
            "figure_png": hashlib.sha256(png_path.read_bytes()).hexdigest(),
            "figure_pdf": hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
        },
    }
    (HERE / "wave25_b6_handoff.json").write_text(
        json.dumps(handoff_doc, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    return {"rebuilt": True, "overall_verdict": verdict_info["overall_verdict"], **results_doc["summary_counts"]}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--rebuild", action="store_true")
    args = parser.parse_args(argv)
    if args.rebuild:
        out = rebuild_outputs()
    else:
        out = verify_committed_outputs()
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
