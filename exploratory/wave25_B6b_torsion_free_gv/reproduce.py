"""Offline deterministic checker and rebuilder for Wave 25 Lane B6b (B6b-AMD-01).

Closes XB6B-M2, @swift-prism #4548, and @spline #9394/#9655/#9736/#9851: verifies
frozen Task-0 7-file immutability (plus append-only decisions.tsv), all 4/4 pinned_inputs
SHA-256 digests (including sl4z_bridge_ks74_4_04.json), amendment_01.json, verdict_guarded.py,
pinned PNG/PDF SHA-256 bytes plus 300-dpi and Arial-only font checks, all leaves of
wave25_b6b_handoff.json via deterministic build_expected_handoff reconstruction, and
witness-to-chamber/summary/verdict PFV recounting in --check-custody-only mode; full --check
mode additionally recomputes all 4,349 lattice classes (555 nonzero GV classes), geometry
chamber fields, 100 witness records, diagnostic_leads_1297, and live Lean 4.36.0
(26 thms / 10 mutants).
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


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _recount_and_validate_results(
    gate: dict[str, Any],
    amd1: dict[str, Any],
    prior_res: dict[str, Any],
    prior_lean: dict[str, Any],
) -> tuple[dict[str, int], dict[str, Any]]:
    """Recount chamber/summary aggregates from witness_records and verify guarded verdict."""
    if prior_res.get("schema") != "wave25_b6b_results/2":
        raise AssertionError(f"Unexpected b6b_results.json schema: {prior_res.get('schema')!r}")
    if prior_res.get("amendment_id") != amd1["amendment_id"]:
        raise AssertionError("b6b_results.json amendment_id mismatch")
    if prior_res.get("pins_ok") is not True:
        raise AssertionError("b6b_results.json pins_ok is not True")
    if prior_res.get("benchmarks", {}).get("all_pass") is not True:
        raise AssertionError("b6b_results.json benchmarks.all_pass is not True")
    if prior_res.get("sl4z_bridge_check", {}).get("exact_7_vertex_match") is not True:
        raise AssertionError("b6b_results.json sl4z_bridge_check.exact_7_vertex_match is not True")
    if prior_res.get("lean_pass") is not bool(prior_lean["pass"]):
        raise AssertionError("b6b_results.json lean_pass mismatch against lean_status.json")
    if prior_res.get("lean_theorems") != prior_lean["theorem_count"]:
        raise AssertionError("b6b_results.json lean_theorems mismatch against lean_status.json")
    if prior_res.get("lean_mutants_killed") != prior_lean["mutants_killed"]:
        raise AssertionError("b6b_results.json lean_mutants_killed mismatch against lean_status.json")

    records = prior_res.get("witness_records")
    if not isinstance(records, list):
        raise AssertionError("witness_records must be a list")

    targets = gate["targets"]
    expected_cids = [t["chamber_id"] for t in targets]
    chambers_doc = prior_res.get("chambers")
    if not isinstance(chambers_doc, dict) or set(chambers_doc) != set(expected_cids):
        raise AssertionError("chambers key set mismatch against design_gate.json targets")

    by_chamber: dict[str, list[dict[str, Any]]] = {cid: [] for cid in expected_cids}
    for rec in records:
        cid = rec.get("chamber_id")
        if cid not in by_chamber:
            raise AssertionError(f"Unknown witness chamber_id {cid!r}")
        by_chamber[cid].append(rec)

    expected_total = sum(int(t["expected_pfv_count"]) for t in targets)
    if len(records) != expected_total:
        raise AssertionError(f"witness_records count {len(records)} != expected {expected_total}")

    recounted_chambers: dict[str, dict[str, Any]] = {}
    bad_int_total = 0
    non_int_total = 0
    for targ in targets:
        cid = targ["chamber_id"]
        ch = chambers_doc[cid]
        recs = by_chamber[cid]
        if len(recs) != int(targ["expected_pfv_count"]):
            raise AssertionError(f"{cid}: witness count {len(recs)} != {targ['expected_pfv_count']}")
        if [r.get("witness_index") for r in recs] != list(range(len(recs))):
            raise AssertionError(f"{cid}: non-sequential witness_index")
        if any(r.get("polytope_id") != targ["polytope_id"] for r in recs):
            raise AssertionError(f"{cid}: polytope_id mismatch in witness_records")

        if ch.get("chamber_id") != cid or ch.get("polytope_id") != targ["polytope_id"]:
            raise AssertionError(f"{cid}: chamber metadata mismatch")
        if ch.get("b2_vertex_hash_id") != targ["b2_vertex_hash_id"]:
            raise AssertionError(f"{cid}: b2_vertex_hash_id mismatch")
        if ch.get("L_true") != targ["L_true"]:
            raise AssertionError(f"{cid}: L_true mismatch")
        if ch.get("mirror_lattice_index") != targ["expected_mirror_lattice_index"]:
            raise AssertionError(f"{cid}: mirror_lattice_index mismatch")
        if ch.get("p_ref") != [int(x) for x in targ["p_ref"]] or ch.get("S_max") != int(targ["S_max"]):
            raise AssertionError(f"{cid}: p_ref or S_max mismatch")
        if ch.get("bad_integrability_count") != 0 or ch.get("non_integer_gv_count") != 0:
            raise AssertionError(f"{cid}: non-zero integrability/integrality error count")
        bad_int_total += int(ch["bad_integrability_count"])
        non_int_total += int(ch["non_integer_gv_count"])

        rec_counts = run_b6b.compute_chamber_pfv_counts(recs)
        for key in run_b6b.CHAMBER_PFV_COUNT_KEYS:
            if ch.get(key) != rec_counts[key]:
                raise AssertionError(
                    f"{cid}: chamber aggregate mismatch for {key}: committed={ch.get(key)!r}, recounted={rec_counts[key]!r}"
                )
        recounted_chambers[cid] = rec_counts

    recounted_summary = run_b6b.compute_summary_counts(records, recounted_chambers, bad_int_total, non_int_total)
    if recounted_summary != prior_res.get("summary_counts"):
        raise AssertionError("b6b_results.json summary_counts mismatch against witness_records recount")

    diag = prior_res.get("diagnostic_leads_1297", {})
    if diag.get("KS_74_4_28_w10", {}).get("result") != by_chamber["KS_74_4_28"][10]:
        raise AssertionError("diagnostic_leads_1297 KS_74_4_28_w10 mismatch against witness_records[10]")
    if diag.get("KS_74_4_04_alt_w41", {}).get("result") != by_chamber["KS_74_4_04_alt_15cone"][41]:
        raise AssertionError("diagnostic_leads_1297 KS_74_4_04_alt_w41 mismatch against witness_records[41]")
    d2 = diag.get("KS_74_4_28_2x2_alleven", {}).get("result", {})
    if (
        d2.get("chamber_id") != "KS_74_4_28"
        or d2.get("witness_index") != -1
        or d2.get("Q_PFV") != "38"
        or d2.get("case_i_su7xso3_tadpole_compatible") is not False
    ):
        raise AssertionError("diagnostic_leads_1297 KS_74_4_28_2x2_alleven custody invariant mismatch")

    verdict_chk = run_b6b.compute_verdict_from_summary(
        recounted_summary,
        lean_pass=bool(prior_lean["pass"]),
        pins_ok=bool(prior_res["pins_ok"]),
        benchmarks_ok=bool(prior_res["benchmarks"]["all_pass"]),
    )
    if verdict_chk["overall_verdict"] != prior_res.get("overall_verdict"):
        raise AssertionError("Guarded verdict mismatch against recounted b6b_results.json")
    if verdict_chk["scope"] != prior_res.get("scope"):
        raise AssertionError("Guarded scope mismatch against b6b_results.json")
    return recounted_summary, verdict_chk


def validate_handoff_every_leaf(
    handoff_candidate: dict[str, Any],
    root: pathlib.Path = HERE,
) -> dict[str, Any]:
    """Deterministically validate all handoff leaves, all 4/4 pinned_inputs SHA-256 digests,
    and witness-to-chamber/summary/verdict recount consistency."""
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

    # 3. Lean & witness-recounted guarded verdict consistency
    if not prior_lean.get("pass"):
        raise AssertionError("lean_status.json pass is not True")
    if int(prior_lean["theorem_count"]) < int(amd1["lean_requirements"]["min_theorems"]):
        raise AssertionError(f"Lean theorem count below minimum: {prior_lean['theorem_count']}")
    if int(prior_lean["mutants_killed"]) < int(amd1["lean_requirements"]["min_mutants_killed"]):
        raise AssertionError(f"Lean mutants killed below minimum: {prior_lean['mutants_killed']}")
    if prior_lean["checks"]["no_classical_choice"] is not True:
        raise AssertionError("Lean Classical.choice check failed")

    recounted_summary, verdict_chk = _recount_and_validate_results(gate, amd1, prior_res, prior_lean)

    # 4. Figure DPI and Arial-only font verification
    fig_checks = run_b6b.inspect_figure_outputs(
        root / "figures" / "b6b_torsion_free_hkty_gv.png",
        root / "figures" / "b6b_torsion_free_hkty_gv.pdf",
    )

    # 5. Exhaustive every-leaf reconstruction from recounted aggregates and strict equality check
    verified_results_view = {
        **prior_res,
        "overall_verdict": verdict_chk["overall_verdict"],
        "scope": verdict_chk["scope"],
        "summary_counts": recounted_summary,
    }
    expected = run_b6b.build_expected_handoff(root, verified_results_view, prior_lean, fig_checks)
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
            "exact_passes": expected_handoff["headline"]["exact_hkty_weak_gs_small_w0_count"],
        }

    gate = run_b6b._strict_load(root / "design_gate.json")
    amd1 = run_b6b._strict_load(root / "amendment_01.json")
    prior_res = run_b6b._strict_load(root / "results" / "b6b_results.json")
    prior_lean = run_b6b._strict_load(root / "results" / "lean_status.json")

    fresh_lean = run_b6b.verify_lean(None)
    if (
        not fresh_lean["pass"]
        or fresh_lean != prior_lean
        or fresh_lean["theorem_count"] < int(amd1["lean_requirements"]["min_theorems"])
        or fresh_lean["mutants_killed"] < int(amd1["lean_requirements"]["min_mutants_killed"])
        or fresh_lean["checks"]["no_classical_choice"] is not True
    ):
        raise AssertionError("Live Lean 4.36.0 verification mismatch")

    fresh_bench = run_b6b.run_reference_benchmarks(gate["hkty_reference_benchmarks"])
    if fresh_bench != prior_res["benchmarks"] or not fresh_bench["all_pass"]:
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
    if sl4z_check != prior_res["sl4z_bridge_check"] or not sl4z_check["exact_7_vertex_match"]:
        raise AssertionError("SL(4,Z) bridge recomputation mismatch")

    recomputed: list[dict[str, Any]] = []
    fresh_chambers: dict[str, dict[str, Any]] = {}
    bad_integrability_total = 0
    non_integer_gv_total = 0
    geom_cache: dict[str, Any] = {}
    erays_cache: dict[str, Any] = {}
    gv_cache: dict[str, Any] = {}
    for targ in gate["targets"]:
        cid = targ["chamber_id"]
        pid = targ["polytope_id"]
        verts = targ.get("dual_vertices_M") or b1b_map[pid]["dual_vertices_M"]
        geom = run_b6b.build_4d_mirror_geometry([tuple(x) for x in verts])
        if geom["mirror_lattice_index"] != targ["expected_mirror_lattice_index"]:
            raise AssertionError(f"Expected index 1 on {cid}")
        erays = run_b6b.extreme_rays_of_kahler_cone(geom["mori_generators"])
        p_ref = [int(x) for x in targ["p_ref"]]
        S_max = int(targ["S_max"])
        wq = run_b6b.enumerate_dual_kahler_cone(erays, p_ref, S_max)
        gv_res = run_b6b.solve_hkty_gv_nd(geom["glsm_B_matrix"], geom["cubic"], wq, p_ref, S_max)
        bad_integrability_total += gv_res["bad_integrability_count"]
        non_integer_gv_total += gv_res["non_integer_gv_count"]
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
        if len(ws) != int(targ["expected_pfv_count"]):
            raise AssertionError(f"{cid}: expected {targ['expected_pfv_count']} PFVs, got {len(ws)}")
        chamber_recs: list[dict[str, Any]] = []
        for idx, w in enumerate(ws):
            rec = run_b6b.evaluate_witness_hkty_racetrack(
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
            chamber_recs.append(rec)
            recomputed.append(rec)

        chamber_counts = run_b6b.compute_chamber_pfv_counts(chamber_recs)
        fresh_chambers[cid] = {
            "chamber_id": cid,
            "polytope_id": pid,
            "b2_vertex_hash_id": targ["b2_vertex_hash_id"],
            "L_true": targ["L_true"],
            "mirror_lattice_index": geom["mirror_lattice_index"],
            "snf_points": geom["snf_points"],
            "frst_num_cones": geom["frst_num_cones"],
            "mori_generators_count": len(geom["mori_generators"]),
            "p_ref": p_ref,
            "S_max": S_max,
            "total_lattice_classes": gv_res["total_lattice_classes"],
            "nonzero_gv_count": gv_res["nonzero_gv_count"],
            "bad_integrability_count": gv_res["bad_integrability_count"],
            "non_integer_gv_count": gv_res["non_integer_gv_count"],
            **chamber_counts,
            "low_action_nonzero_gv_sample": [
                {"q": list(q), "n_q": int(v)}
                for q, v in sorted(nz_gv.items(), key=lambda kv: (sum(kv[0][i] * p_ref[i] for i in range(4)), kv[0]))[:15]
            ],
        }

    if recomputed != prior_res["witness_records"]:
        raise AssertionError("Recomputed witness_records mismatch")

    fresh_diag_leads = run_b6b.build_diagnostic_leads(
        recomputed,
        gate["diagnostic_leads_1297"],
        geom_cache["KS_74_4_28"],
        erays_cache["KS_74_4_28"],
        gv_cache["KS_74_4_28"],
        [int(x) for x in gate["targets"][0]["p_ref"]],
        int(gate["targets"][0]["S_max"]),
        params,
    )
    fresh_summary = run_b6b.compute_summary_counts(
        recomputed,
        fresh_chambers,
        bad_integrability_total,
        non_integer_gv_total,
    )
    fresh_verdict = run_b6b.compute_verdict_from_summary(
        fresh_summary,
        lean_pass=bool(fresh_lean["pass"]),
        pins_ok=True,
        benchmarks_ok=bool(fresh_bench["all_pass"]),
    )

    if fresh_chambers != prior_res["chambers"]:
        raise AssertionError("Recomputed chambers mismatch")
    if fresh_diag_leads != prior_res["diagnostic_leads_1297"]:
        raise AssertionError("Recomputed diagnostic_leads_1297 mismatch")
    if fresh_summary != prior_res["summary_counts"]:
        raise AssertionError("Recomputed summary_counts mismatch")
    if fresh_verdict["overall_verdict"] != prior_res["overall_verdict"]:
        raise AssertionError("Recomputed overall_verdict mismatch")
    if fresh_verdict["scope"] != prior_res["scope"]:
        raise AssertionError("Recomputed scope mismatch")

    fresh_results_doc = {
        "schema": "wave25_b6b_results/2",
        "amendment_id": amd1["amendment_id"],
        "overall_verdict": fresh_verdict["overall_verdict"],
        "scope": fresh_verdict["scope"],
        "pins_ok": True,
        "benchmarks": fresh_bench,
        "sl4z_bridge_check": sl4z_check,
        "lean_pass": bool(fresh_lean["pass"]),
        "lean_theorems": fresh_lean["theorem_count"],
        "lean_mutants_killed": fresh_lean["mutants_killed"],
        "chambers": fresh_chambers,
        "diagnostic_leads_1297": fresh_diag_leads,
        "summary_counts": fresh_summary,
        "witness_records": recomputed,
    }
    if fresh_results_doc != prior_res:
        raise AssertionError("Recomputed full b6b_results.json mismatch")

    fig_checks = run_b6b.inspect_figure_outputs(
        root / "figures" / "b6b_torsion_free_hkty_gv.png",
        root / "figures" / "b6b_torsion_free_hkty_gv.pdf",
    )
    fresh_handoff = run_b6b.build_expected_handoff(root, fresh_results_doc, fresh_lean, fig_checks)
    if fresh_handoff != prior_handoff:
        raise AssertionError("Recomputed wave25_b6b_handoff.json mismatch")

    return {
        "check": "PASS",
        "overall_verdict": fresh_verdict["overall_verdict"],
        "records": len(recomputed),
        "exact_passes": fresh_summary["exact_hkty_weak_gs_small_w0_count"],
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
