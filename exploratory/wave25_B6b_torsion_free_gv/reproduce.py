"""Offline deterministic checker and rebuilder for Wave 25 Lane B6b."""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "lean") not in sys.path:
    sys.path.insert(0, str(HERE / "lean"))

import run_b6b  # noqa: E402


def verify_committed_outputs() -> dict:
    gate = run_b6b._strict_load(HERE / "design_gate.json")
    prior_res = run_b6b._strict_load(HERE / "results" / "b6b_results.json")
    prior_lean = run_b6b._strict_load(HERE / "results" / "lean_status.json")
    prior_handoff = run_b6b._strict_load(HERE / "wave25_b6b_handoff.json")

    assert hashlib.sha256((HERE / "design_gate.json").read_bytes()).hexdigest() == prior_handoff["design_gate_sha256"]
    assert hashlib.sha256((HERE / "verdict.py").read_bytes()).hexdigest() == prior_handoff["verdict_py_sha256"]
    for key, rel in (
        ("b6b_results_json", "results/b6b_results.json"),
        ("lean_status_json", "results/lean_status.json"),
        ("figure_png", "figures/b6b_torsion_free_hkty_gv.png"),
        ("figure_pdf", "figures/b6b_torsion_free_hkty_gv.pdf"),
    ):
        assert hashlib.sha256((HERE / rel).read_bytes()).hexdigest() == prior_handoff["pinned_outputs_sha256"][key]

    # Re-run full computation in-memory / verify exact match with committed witness_records & counts
    # Temporarily compute without overwriting figures/json timestamps? No: run_all writes identical results_doc!
    # Check exact witness_records equality via dry recompute of all 4 chambers:
    fresh_lean = run_b6b.verify_lean(None)
    assert fresh_lean["pass"] is True
    assert fresh_lean["theorems"] == prior_lean["theorems"]
    assert fresh_lean["mutants_killed"] == prior_lean["mutants_killed"] == 7

    fresh_bench = run_b6b.run_reference_benchmarks(gate["hkty_reference_benchmarks"])
    assert fresh_bench == prior_res["benchmarks"]

    b1b = run_b6b._strict_load(HERE / gate["pinned_inputs"]["b1b_to_b2_handoff_json"]["path"])
    b2b = run_b6b._strict_load(HERE / gate["pinned_inputs"]["b1b_handoff_evaluated_json"]["path"])
    b2_gate = run_b6b._strict_load(HERE / gate["pinned_inputs"]["b2_design_gate_json"]["path"])
    b1b_map = {c["polytope_id"]: c for c in b1b["candidates"]}
    b2b_map = {r["polytope_id"]: r for r in b2b["results"]}
    params = gate["parameters"]

    recomputed = []
    for targ in gate["targets"]:
        cid = targ["chamber_id"]
        pid = targ["polytope_id"]
        verts = targ.get("dual_vertices_M") or b1b_map[pid]["dual_vertices_M"]
        geom = run_b6b.build_4d_mirror_geometry([tuple(x) for x in verts])
        erays = run_b6b.extreme_rays_of_kahler_cone(geom["mori_generators"])
        p_ref = [int(x) for x in targ["p_ref"]]
        S_max = int(targ["S_max"])
        wq = run_b6b.enumerate_dual_kahler_cone(erays, p_ref, S_max)
        gv_res = run_b6b.solve_hkty_gv_nd(geom["glsm_B_matrix"], geom["cubic"], wq, p_ref, S_max)
        assert gv_res["bad_integrability_count"] == 0
        assert gv_res["non_integer_gv_count"] == 0
        nz_gv = {q: v for q, v in gv_res["n_gv"].items() if v != 0}
        if targ["source"] == "b1b_handoff_evaluated":
            ws = b2b_map[pid]["all_certified_pfv_witnesses"]
        else:
            box4 = b2_gate["stage1_pfv_engine"]["search_box_by_h21"]["4"]
            ws = run_b6b.search_4d_pfvs_for_geometry(
                geom,
                run_b6b.Fraction(targ["L_true"]),
                int(box4["M_max_abs"]),
                int(box4["M_max_L1"]),
                int(box4["K_max_abs"]),
                str(box4["M_parity"]),
            )
        for idx, w in enumerate(ws):
            recomputed.append(
                run_b6b.evaluate_witness_hkty_racetrack(
                    cid,
                    pid,
                    idx,
                    w,
                    erays,
                    nz_gv,
                    p_ref,
                    S_max,
                    float(params["weak_coupling_gs_max"]),
                    float(params["small_w0_dkm_threshold"]),
                    float(params["multi_shell_gs_rel_shift_max"]),
                    int(params["multi_shell_max_shells"]),
                )
            )

    assert recomputed == prior_res["witness_records"]
    assert prior_handoff["headline"] == prior_res["summary_counts"]
    assert prior_handoff["overall_verdict"] == prior_res["overall_verdict"] == "B6B-EXACT-HKTY-RACETRACK-CANDIDATE"
    return {
        "check": "PASS",
        "overall_verdict": prior_res["overall_verdict"],
        "records": len(recomputed),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    if args.check:
        out = verify_committed_outputs()
    else:
        out = run_b6b.run_all()
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
