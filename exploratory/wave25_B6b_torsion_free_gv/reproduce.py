"""Offline deterministic checker and rebuilder for Wave 25 Lane B6b (B6b-AMD-01).

Closes XB6B-M2 & @swift-prism #4548: verifies frozen Task-0 immutability,
all 4/4 pinned_inputs SHA-256 digests (including sl4z_bridge_ks74_4_04.json),
amendment_01.json, verdict_guarded.py, Lean 4.36.0 (26 thms / 10 mutants),
Arial-only 300-dpi figures, 100% of wave25_b6b_handoff.json leaves via
deterministic build_expected_handoff reconstruction, and full exact-Fraction
HKTY/LP/80-digit Li_2 recomputation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
from typing import Any

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
if str(HERE / "lean") not in sys.path:
    sys.path.insert(0, str(HERE / "lean"))

import run_b6b  # noqa: E402
from verdict_guarded import compute_verdict_guarded  # noqa: E402


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def validate_handoff_every_leaf(
    handoff_candidate: dict[str, Any],
    root: pathlib.Path = HERE,
) -> dict[str, Any]:
    """Deterministically validate 100% of handoff leaves and all 4/4 pinned_inputs SHA-256 digests."""
    gate = run_b6b._strict_load(root / "design_gate.json")
    amd1 = run_b6b._strict_load(root / "amendment_01.json")
    prior_res = run_b6b._strict_load(root / "results" / "b6b_results.json")
    prior_lean = run_b6b._strict_load(root / "results" / "lean_status.json")

    # 1. Frozen Task-0 immutability vs amendment_01.json
    if _sha256_file(root / "design_gate.json") != amd1["base_design_gate_sha256"]:
        raise AssertionError("Frozen design_gate.json SHA mismatch")
    if _sha256_file(root / "verdict.py") != amd1["base_verdict_py_sha256"]:
        raise AssertionError("Frozen verdict.py SHA mismatch")
    if _sha256_file(root / "tests" / "test_gate.py") != amd1["base_test_gate_sha256"]:
        raise AssertionError("Frozen tests/test_gate.py SHA mismatch")

    # 2. All 4/4 pinned_inputs SHA-256 digests verified against both design_gate.json & amendment_01.json
    if set(gate["pinned_inputs"]) != set(amd1["pinned_inputs_sha256"]):
        raise AssertionError("pinned_inputs key mismatch between design_gate.json and amendment_01.json")
    for key, info in gate["pinned_inputs"].items():
        p = root / info["path"]
        if not p.is_file():
            raise AssertionError(f"Missing pinned input {p}")
        actual = _sha256_file(p)
        if actual != info["sha256"] or actual != amd1["pinned_inputs_sha256"][key]["sha256"]:
            raise AssertionError(f"Pinned input SHA mismatch for {key} ({info['path']}): {actual}")

    # 3. Lean & guarded verdict consistency against results/lean_status.json and results/b6b_results.json
    if not prior_lean.get("pass"):
        raise AssertionError("lean_status.json pass is not True")
    if int(prior_lean["theorem_count"]) < int(amd1["lean_requirements"]["min_theorems"]):
        raise AssertionError(f"Lean theorem count below minimum: {prior_lean['theorem_count']}")
    if int(prior_lean["mutants_killed"]) < int(amd1["lean_requirements"]["min_mutants_killed"]):
        raise AssertionError(f"Lean mutants killed below minimum: {prior_lean['mutants_killed']}")
    if prior_lean["checks"]["no_classical_choice"] is not True:
        raise AssertionError("Lean Classical.choice check failed")

    sc = prior_res["summary_counts"]
    verdict_chk = compute_verdict_guarded(
        {
            "lean_pass": bool(prior_lean["pass"]),
            "pins_ok": bool(prior_res["pins_ok"]),
            "benchmarks_ok": bool(prior_res["benchmarks"]["all_pass"]),
            "total_pfvs_evaluated": sc["total_pfvs_evaluated"],
            "bad_integrability_count": sc["bad_integrability_count"],
            "non_integer_gv_count": sc["non_integer_gv_count"],
            "opposite_sign_weak_gs_small_w0_count": sc["opposite_sign_weak_gs_small_w0_count"],
            "same_sign_nonzero_axion_weak_gs_small_w0_count": sc["same_sign_nonzero_axion_weak_gs_small_w0_count"],
            "exact_hkty_weak_gs_small_w0_count": sc["exact_hkty_weak_gs_small_w0_count"],
            "lp_complete_pass_count": sc["lp_complete_s2_pass_count"],
            "multi_shell_stable_lp_s2_pass_count": sc["multi_shell_stable_lp_s2_pass_count"],
            "multi_shell_stable_pass_count": sc["multi_shell_stable_lp_5shell_complete_count"],
            "case_i_su7xso3_tadpole_compatible_pass_count": sc["case_i_su7xso3_tadpole_compatible_pass_count"],
            "ks74_28_pass_count": sc["ks74_28_pass_count"],
            "ks74_04_native_16cone_pass_count": sc["ks74_04_native_16cone_pass_count"],
            "ks74_04_alt_15cone_pass_count": sc["ks74_04_alt_15cone_pass_count"],
            "ks74_05_pass_count": sc["ks74_05_pass_count"],
        }
    )
    if verdict_chk["overall_verdict"] != prior_res["overall_verdict"]:
        raise AssertionError("Guarded verdict mismatch against b6b_results.json")

    # 4. Figure DPI and Arial-only font verification
    fig_checks = run_b6b.inspect_figure_outputs(
        root / "figures" / "b6b_torsion_free_hkty_gv.png",
        root / "figures" / "b6b_torsion_free_hkty_gv.pdf",
    )

    # 5. Exhaustive every-leaf reconstruction and strict equality check
    expected = run_b6b.build_expected_handoff(root, prior_res, prior_lean, fig_checks)
    if handoff_candidate != expected:
        raise AssertionError("wave25_b6b_handoff.json mismatch against deterministic expected handoff")
    return expected


def verify_committed_outputs(root: pathlib.Path = HERE, *, custody_only: bool = False) -> dict[str, Any]:
    prior_handoff = run_b6b._strict_load(root / "wave25_b6b_handoff.json")
    expected_handoff = validate_handoff_every_leaf(prior_handoff, root=root)
    if custody_only:
        return {
            "check": "PASS_CUSTODY_ONLY",
            "overall_verdict": expected_handoff["overall_verdict"],
            "schema": expected_handoff["schema"],
        }

    gate = run_b6b._strict_load(root / "design_gate.json")
    amd1 = run_b6b._strict_load(root / "amendment_01.json")
    prior_res = run_b6b._strict_load(root / "results" / "b6b_results.json")
    prior_lean = run_b6b._strict_load(root / "results" / "lean_status.json")

    fresh_lean = run_b6b.verify_lean(None)
    if (
        not fresh_lean["pass"]
        or fresh_lean["theorems"] != prior_lean["theorems"]
        or fresh_lean["mutants_killed"] != prior_lean["mutants_killed"]
        or fresh_lean["theorem_count"] < int(amd1["lean_requirements"]["min_theorems"])
        or fresh_lean["mutants_killed"] < int(amd1["lean_requirements"]["min_mutants_killed"])
    ):
        raise AssertionError("Live Lean 4.36.0 verification mismatch")

    fresh_bench = run_b6b.run_reference_benchmarks(gate["hkty_reference_benchmarks"])
    if fresh_bench != prior_res["benchmarks"]:
        raise AssertionError("Reference benchmarks mismatch")

    b1b = run_b6b._strict_load(root / gate["pinned_inputs"]["b1b_to_b2_handoff_json"]["path"])
    b2b = run_b6b._strict_load(root / gate["pinned_inputs"]["b1b_handoff_evaluated_json"]["path"])
    bridge = run_b6b._strict_load(root / gate["pinned_inputs"]["sl4z_bridge_ks74_4_04_json"]["path"])
    b2_gate = run_b6b._strict_load(root / gate["pinned_inputs"]["b2_design_gate_json"]["path"])
    b1b_map = {c["polytope_id"]: c for c in b1b["candidates"]}
    b2b_map = {r["polytope_id"]: r for r in b2b["results"]}
    params = gate["parameters"]

    sl4z_check = run_b6b._verify_sl4z_bridge(
        bridge,
        b1b_map["KS_74_4_04"]["dual_vertices_M"],
        gate["targets"][2]["dual_vertices_M"],
    )
    if sl4z_check != prior_res["sl4z_bridge_check"]:
        raise AssertionError("SL(4,Z) bridge recomputation mismatch")

    recomputed = []
    geom_cache: dict[str, Any] = {}
    erays_cache: dict[str, Any] = {}
    gv_cache: dict[str, Any] = {}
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
        if gv_res["bad_integrability_count"] != 0 or gv_res["non_integer_gv_count"] != 0:
            raise AssertionError(f"HKTY integrability/integrality failed on {cid}")
        nz_gv = {q: v for q, v in gv_res["n_gv"].items() if v != 0}
        geom_cache[cid] = geom
        erays_cache[cid] = erays
        gv_cache[cid] = gv_res["n_gv"]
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
                    mori_gens=geom["mori_generators"],
                )
            )

    if recomputed != prior_res["witness_records"]:
        raise AssertionError("Recomputed witness_records mismatch")

    nz28 = {q: v for q, v in gv_cache["KS_74_4_28"].items() if v != 0}
    re_2x2 = run_b6b._evaluate_diagnostic_2x2(
        gate["diagnostic_leads_1297"]["KS_74_4_28_2x2_alleven"],
        geom_cache["KS_74_4_28"],
        erays_cache["KS_74_4_28"],
        nz28,
        gate["targets"][0]["p_ref"],
        int(gate["targets"][0]["S_max"]),
        params,
    )
    if re_2x2 != prior_res["diagnostic_leads_1297"]["KS_74_4_28_2x2_alleven"]["result"]:
        raise AssertionError("Recomputed diagnostic 2x2 mismatch")

    return {
        "check": "PASS",
        "overall_verdict": prior_res["overall_verdict"],
        "records": len(recomputed),
        "exact_passes": prior_res["summary_counts"]["exact_hkty_weak_gs_small_w0_count"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--check-custody-only", action="store_true")
    args = parser.parse_args(argv)
    if args.check:
        out = verify_committed_outputs(custody_only=args.check_custody_only)
    else:
        out = run_b6b.run_all()
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
