"""Deterministic handoff builder and standalone --check verifier for Wave 25 Lane B1c.

Works 100% standalone in both the git worktree and a .git-less mirror copy using pinned
inputs/champion_polytopes.json (no external scratch cache required for --check).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
LIB_DIR = HERE / "lib"
for _p in (str(HERE), str(LIB_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import verdict as V
import toric_b1b as tb
import toric_geometry as tg
import hkty_gv as hkty
import run_b1c
import lean_check
import figures_b1c

GATE_PATH = HERE / "design_gate.json"
VERDICT_PATH = HERE / "verdict.py"
INPUTS_PATH = HERE / "inputs" / "champion_polytopes.json"
RESULTS_PATH = HERE / "results" / "b1c_results.json"
LEAN_STATUS_PATH = HERE / "lean_status.json"
HANDOFF_PATH = HERE / "wave25_b1c_handoff.json"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_handoff() -> dict[str, Any]:
    gate = V.load_strict_json(GATE_PATH)
    res = V.load_strict_json(RESULTS_PATH)
    lean_st = V.load_strict_json(LEAN_STATUS_PATH)
    png_path = HERE / "figures" / "b1c_high_l_ks_landscape.png"
    pdf_path = HERE / "figures" / "b1c_high_l_ks_landscape.pdf"

    p0 = res["P0_census"]["stats"]
    p1 = res["P1_high_L_exchange_exhaustion"]
    p2 = res["P2_high_L_moritz_trilayer_screen"]
    p3 = res["P3_ks106_4_17_exact_hkty_gv"]

    link4_slots = {
        slot: "OPEN_no_stabilized_kahler_moduli_or_uplift"
        for slot in gate["preregistered_stages"]["P5_reproducibility_and_handoff"]["link4_slots_must_all_be_open"]
    }

    p0_pass = (p0["hodge_pairs"] == 88 and p0["total_polytopes"] == 762 and p0["parse_mismatches"] == 0)
    p1_pass = (
        len(p1["h11_ge_81_survivors_L17_clean"]) == 2
        and all(x["symmetric_pfv_hits_in_frozen_box"] == 0 for x in p1["h11_ge_81_survivors_L17_clean"])
    )
    p2_pass = (len(p2["certified_case1_p2_polytopes"]) >= 1 and len(p2["certified_case1_marks"]) >= 10)
    hkty_zero_err = (
        p3["hkty_gv_extraction"]["bad_integrability_count"] == 0
        and p3["hkty_gv_extraction"]["non_integer_gv_count"] == 0
    )
    p3_pass = (
        hkty_zero_err
        and p3["pfv_summary"]["lp_complete_multishell_finalists_count"] >= 1
    )
    p4_pass = (
        lean_st["pass"] is True
        and lean_st["theorem_count"] >= gate["preregistered_stages"]["P4_lean_formalization"]["min_theorems"]
        and lean_st["mutations_killed"] >= gate["preregistered_stages"]["P4_lean_formalization"]["min_live_mutations_killed"]
        and lean_st["zero_classical_choice"] is True
    )
    p5_pass = (png_path.exists() and pdf_path.exists() and INPUTS_PATH.exists())

    stage_grades = {
        "P0_census": "PASS" if p0_pass else "FAIL",
        "P1_high_L_exchange_exhaustion": "PASS" if p1_pass else "FAIL",
        "P2_high_L_moritz_trilayer_screen": "PASS" if p2_pass else "FAIL",
        "P3_exact_hkty_gv_and_multishell_racetrack": "PASS" if p3_pass else "FAIL",
        "P4_lean_formalization": "PASS" if p4_pass else "FAIL",
        "P5_reproducibility_and_handoff": "PASS" if p5_pass else "FAIL",
    }
    metrics = {
        "certified_high_L_case1_p2_polytopes": len(p2["certified_case1_p2_polytopes"]),
        "lp_complete_multishell_even_m_hkty_finalists": p3["pfv_summary"]["lp_complete_multishell_finalists_count"],
        "lp_complete_multishell_all_even_hkty_finalists": p3["pfv_summary"]["lp_complete_multishell_all_even_finalists_count"],
        "hkty_zero_integrability_and_integrality_errors": hkty_zero_err,
        "link4_all_5_slots_open": all(v.startswith("OPEN_") for v in link4_slots.values()),
    }
    verdict_out = V.reduce_verdict(stage_grades, metrics)

    # Compact B2/B6b/B8/E-Matrix-compatible Case I mark rows (no bulky full cone arrays in handoff;
    # full 0..140 points and cones live in results/b1c_results.json!)
    compact_marks = []
    for m in p2["certified_case1_marks"]:
        row = {
            "mark_id": m["mark_id"],
            "polytope_id": m["polytope_id"],
            "b2_vertex_hash_id": m["b2_vertex_hash_id"],
            "h11": m["h11"],
            "h21": m["h21"],
            "favorable": m["favorable"],
            "snf_N_active": m["snf_N_active"],
            "snf_M_active": m["snf_M_active"],
            "surface_type": m["surface_type"],
            "S_type": m["S_type"],
            "target_ray": m["target_ray"],
            "target_ray_point": m["target_ray_point"],
            "star_verts": m["star_verts"],
            "meet_S_cy3": m["meet_S_cy3"],
            "contraction_status": m["contraction_status"],
            "cones_count": m["cones_count"],
            "primal_fan_sha256": m["primal_fan_sha256"],
            "parity_t": m["parity_t"],
            "h21_plus": m["h21_plus"],
            "o5_curves_count": m["o5_curves_count"],
            "o7_intersections_count": m["o7_intersections_count"],
            "L_all": m["L_all"],
            "s_is_o7": m["s_is_o7"],
            "o7_hits_S": m["o7_hits_S"],
            "o7_meeting_S": m["o7_meeting_S"],
            "o3_on_S": m["o3_on_S"],
            "e3_condenser_count": m["e3_condenser_count"],
            "so8_condenser_count": m["so8_condenser_count"],
            "disjoint_rigid_rank": m["disjoint_rigid_rank"],
            "b_case1_fw_unconditional_rank": m["b_case1_fw_audit"]["neutral_rank_unconditional_zero_flux"],
            "b_case1_fw_target_rank": m["b_case1_fw_audit"]["neutral_rank_target"],
            "b_case1_fw_deficit_e3_count": len(m["b_case1_fw_audit"]["deficit_e3_list"]),
            "b_case1_fw_mod4_fail_count": len(m["b_case1_fw_audit"]["mod4_fw_fail_e3_list"]),
            "b_case1_fw_full_unconditional_zero_flux": m["b_case1_fw_audit"]["full_unconditional_zero_flux_rank_achieved"],
            "mobile_o7_divisors": m["b_case1_fw_audit"]["mobile_o7_divisors"],
            "short_range_gravity_intake": {"model": "unmatched"},
        }
        if m["surface_type"] == "P2":
            row["case_I_L_bulk"] = m["case_I_L_bulk"]
            row["case_I_su7_so3_L_net"] = m["case_I_su7_so3_L_net"]
            row["c3_z3_local_action"] = m["local_c3_z3_check"]["c3_z3_local_action"]
        else:
            row["case_I_L_bulk_if_o7_plus"] = m["case_I_L_bulk_if_o7_plus"]
            row["non_dp0_o7_sign_status"] = m["non_dp0_o7_sign_status"]
        compact_marks.append(row)

    # Compact finalist table for KS_106_4_17
    compact_finalists = []
    for r in p3["lp_complete_multishell_finalists"]:
        ms = r["multi_shell_li2"]
        compact_finalists.append({
            "witness_index": r["witness_index"],
            "M": r["M"],
            "K_pub": r["K_pub"],
            "p": r["p"],
            "Q_PFV": r["Q_PFV"],
            "all_even_both": r["all_even_both"],
            "case_I_su7_so3_L_net": r["case_I_su7_so3_L_net"],
            "case_I_su7_so3_headroom": r["case_I_su7_so3_headroom"],
            "s1": r["s1"],
            "s2": r["s2"],
            "S_s1_exact_gv": r["S_s1_exact_gv"],
            "S_s2_exact_gv": r["S_s2_exact_gv"],
            "two_shell_gs": r["two_shell_gs"],
            "two_shell_w0_dkm": r["two_shell_w0_dkm"],
            "multi_shell_gs": ms["gs"],
            "multi_shell_w0_dkm": ms["w0_dkm"],
            "multi_shell_residual": ms["residual"],
            "multi_shell_gs_rel_shift": ms["gs_rel_shift_vs_2shell"],
            "lp_complete_s2": r["lp_complete_s2"],
            "lp_complete_multi": r["lp_complete_multi"],
            "stable_pass": ms["stable_pass"],
        })

    handoff = {
        "schema_version": "wave25-B1c-handoff-v1",
        "lane": "B1c-HighL-KS",
        "base_commit": gate["base_commit"],
        "verdict": verdict_out["verdict"],
        "verdict_reason": verdict_out["reason"],
        "stage_grades": stage_grades,
        "summary_metrics": metrics,
        "link3_full_pass_claimed": False,
        "link4_gate5_claimed": False,
        "link4_slots": link4_slots,
        "short_range_gravity_intake": {"model": "unmatched"},
        "compute": {
            "tracked_runs": 0,
            "remote_spend_usd": 0.0,
            "zero_slot_local_only": True,
        },
        "pinned_artifacts": {
            "design_gate_json_sha256": sha256_file(GATE_PATH),
            "verdict_py_sha256": sha256_file(VERDICT_PATH),
            "champion_polytopes_json_sha256": sha256_file(INPUTS_PATH),
            "b1c_results_json_sha256": sha256_file(RESULTS_PATH),
            "lean_source_sha256": sha256_file(HERE / "lean" / "HighLKSCert.lean"),
            "lean_status_json_sha256": sha256_file(LEAN_STATUS_PATH),
            "figure_png_sha256": sha256_file(png_path),
            "figure_pdf_sha256": sha256_file(pdf_path),
        },
        "census_summary": p0,
        "high_L_exchange_exhaustion": p1,
        "certified_case1_marks": compact_marks,
        "ks106_4_17_hkty_summary": {
            "polytope_id": p3["polytope_id"],
            "b2_vertex_hash_id": p3["b2_vertex_hash_id"],
            "L_all": p3["L_all"],
            "case_I_L_bulk": p3["case_I_L_bulk"],
            "case_I_su7_so3_L_net": p3["case_I_su7_so3_L_net"],
            "mirror_frst_cones": p3["mirror_geometry"]["frst_num_cones"],
            "hkty_p_ref": p3["hkty_gv_extraction"]["p_ref"],
            "hkty_S_max": p3["hkty_gv_extraction"]["S_max"],
            "hkty_dual_kahler_classes": p3["hkty_gv_extraction"]["dual_kahler_classes_count"],
            "hkty_nonzero_gv_count": p3["hkty_gv_extraction"]["nonzero_gv_count"],
            "hkty_bad_integrability": p3["hkty_gv_extraction"]["bad_integrability_count"],
            "hkty_non_integer_gv": p3["hkty_gv_extraction"]["non_integer_gv_count"],
            "pfv_summary": p3["pfv_summary"],
            "lp_complete_multishell_finalists": compact_finalists,
        },
        "explicit_open_scope": gate["explicit_open_scope"],
    }
    return handoff


def run_check() -> None:
    """Standalone deterministic verification (works in .git-less extracts without external caches)."""
    handoff_disk = V.load_strict_json(HANDOFF_PATH)
    handoff_rebuilt = build_handoff()
    if V.dump_strict_json(handoff_disk) != V.dump_strict_json(handoff_rebuilt):
        raise AssertionError("wave25_b1c_handoff.json is not byte-identical to deterministic rebuild!")

    # Verify pinned artifact digests match disk
    pins = handoff_disk["pinned_artifacts"]
    assert pins["design_gate_json_sha256"] == sha256_file(GATE_PATH)
    assert pins["verdict_py_sha256"] == sha256_file(VERDICT_PATH)
    assert pins["champion_polytopes_json_sha256"] == sha256_file(INPUTS_PATH)
    assert pins["b1c_results_json_sha256"] == sha256_file(RESULTS_PATH)
    assert pins["lean_source_sha256"] == sha256_file(HERE / "lean" / "HighLKSCert.lean")
    assert pins["lean_status_json_sha256"] == sha256_file(LEAN_STATUS_PATH)
    assert pins["figure_png_sha256"] == sha256_file(HERE / "figures" / "b1c_high_l_ks_landscape.png")
    assert pins["figure_pdf_sha256"] == sha256_file(HERE / "figures" / "b1c_high_l_ks_landscape.pdf")

    # Independently recompute KS_106_4_17 mirror geometry + exact HKTY GV (S_max=17) + headline witnesses from inputs!
    inp = V.load_strict_json(INPUTS_PATH)
    res = V.load_strict_json(RESULTS_PATH)
    ent106 = inp["polytopes"]["KS_106_4_17"]["entry"]
    vM106 = [tuple(int(x) for x in v) for v in ent106["raw_vertices"]]
    geom = tg.build_4d_mirror_geometry(vM106)
    p3 = res["P3_ks106_4_17_exact_hkty_gv"]
    assert geom["cubic"] == p3["mirror_geometry"]["cubic"]
    assert geom["c2"] == p3["mirror_geometry"]["c2"]
    assert geom["mori_generators"] == p3["mirror_geometry"]["mori_generators"]
    assert geom["glsm_B_matrix"] == p3["mirror_geometry"]["glsm_B_matrix"]

    erays = tg.extreme_rays_of_kahler_cone(geom["mori_generators"])
    p_ref = p3["hkty_gv_extraction"]["p_ref"]
    S_max = p3["hkty_gv_extraction"]["S_max"]
    wq = tg.enumerate_dual_kahler_cone(erays, p_ref, S_max)
    gv_res = hkty.solve_hkty_gv_nd(geom["glsm_B_matrix"], geom["cubic"], wq, p_ref, S_max)
    assert gv_res["bad_integrability_count"] == 0 and gv_res["non_integer_gv_count"] == 0
    nz_gv = {q: int(v) for q, v in gv_res["n_gv"].items() if v != 0}
    saved_gv = {tuple(int(x) for x in q): int(v) for q, v in p3["hkty_gv_extraction"]["nonzero_gv_table"]}
    assert nz_gv == saved_gv, "Recomputed exact HKTY GV table mismatch!"

    # Re-verify all 12 LP-complete 5-shell finalists against live exact HKTY evaluation
    for fin in p3["lp_complete_multishell_finalists"]:
        w_in = {
            "M": fin["M"],
            "K_pub": fin["K_pub"],
            "p": fin["p"],
            "Q_PFV": fin["Q_PFV"],
            "L_budget": "56",
            "all_even_M": all(x % 2 == 0 for x in fin["M"]),
            "all_even_K": all(x % 2 == 0 for x in fin["K_pub"]),
        }
        rec = hkty.evaluate_witness_hkty_racetrack(
            "KS_106_4_17_15cone", "KS_106_4_17", fin["witness_index"], w_in,
            erays, nz_gv, p_ref, S_max, 0.25, 1e-4, 0.05, 5,
        )
        assert rec["s1"] == fin["s1"] and rec["s2"] == fin["s2"]
        assert rec["S_s1_exact_gv"] == fin["S_s1_exact_gv"] and rec["S_s2_exact_gv"] == fin["S_s2_exact_gv"]
        assert abs(rec["multi_shell_li2"]["gs"] - fin["multi_shell_li2"]["gs"]) < 1e-12
        assert abs(rec["multi_shell_li2"]["w0_dkm"] - fin["multi_shell_li2"]["w0_dkm"]) < 1e-18
        assert rec["lp_complete_s2"] is True and rec["lp_complete_multi"] is True
        assert rec["multi_shell_li2"]["stable_pass"] is True

    # Independently re-certify KS_106_4_17 r=19 Case I P^2 mark + B_CaseI unimodular 82/82 FW from pinned vertices!
    m19_live = run_b1c.certify_case1_mark_complete(ent106, "KS_106_4_17", 19, [4, 26, 27], "P2", (1, 1, 1, 1), include_cones_and_points=False)
    m19_saved = next(m for m in res["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"] if m["polytope_id"] == "KS_106_4_17" and m["surface_type"] == "P2" and m["target_ray"] == 19)
    assert m19_live["primal_fan_sha256"] == m19_saved["primal_fan_sha256"]
    assert m19_live["b_case1_fw_audit"] == m19_saved["b_case1_fw_audit"]
    assert m19_live["b_case1_fw_audit"]["full_unconditional_zero_flux_rank_achieved"] is True

    print(
        f"CHECK_PASS | verdict={handoff_disk['verdict']} | "
        f"KS_106_4_17 r=19 fan={m19_live['primal_fan_sha256'][:16]}... | "
        f"HKTY={len(nz_gv)}/1485 exact GVs (0 err) | "
        f"finalists={len(p3['lp_complete_multishell_finalists'])} (all_even={len(p3['all_even_finalists'])})"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="Verify all pinned artifacts and recompute exact HKTY + Case I checks")
    ap.add_argument("--build-handoff", action="store_true", help="Write wave25_b1c_handoff.json from current results, lean_status, and figures")
    args = ap.parse_args()
    if args.build_handoff:
        h = build_handoff()
        HANDOFF_PATH.write_text(V.dump_strict_json(h), encoding="utf-8")
        print(f"Wrote {HANDOFF_PATH} (verdict={h['verdict']}, sha256={sha256_file(HANDOFF_PATH)[:16]}...)")
    if args.check or not args.build_handoff:
        run_check()


if __name__ == "__main__":
    main()
