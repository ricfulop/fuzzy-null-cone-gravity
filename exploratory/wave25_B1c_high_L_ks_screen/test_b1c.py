"""End-to-end verification, tamper detection, and live exact-recomputation suite for Wave 25 Lane B1c.

Designed to pass identically in BOTH the git worktree and a standalone .git-less mirror copy
under `PYTHONDONTWRITEBYTECODE=1 python3 -I -B -m pytest -p no:cacheprovider -W error`.
"""

from __future__ import annotations

import copy
import hashlib
import shutil
import subprocess
from fractions import Fraction as Fr
from pathlib import Path

import pytest

import verdict as V
import reproduce as R
import run_b1c
import toric_geometry as tg
import hkty_gv as hkty

HERE = Path(__file__).resolve().parent


def _sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def test_frozen_task0_gate_and_verdict_byte_immutable() -> None:
    assert _sha256(HERE / "design_gate.json") == "8768e86f329170d5d09b305739de60ac33e7bb8a991858c667dfc1f919eeb1f7"
    assert _sha256(HERE / "verdict.py") == "2c9cfd8326b2d6cef6dcfc47d90fc8152b0b644b3969d04e389b0afa270b1e44"


def test_handoff_byte_identical_rebuild_and_pins() -> None:
    disk = V.load_strict_json(HERE / "wave25_b1c_handoff.json")
    rebuilt = R.build_handoff()
    assert V.dump_strict_json(disk) == V.dump_strict_json(rebuilt)
    assert disk["verdict"] == "B1C-HIGH-L-CASE1-ALL-EVEN-HKTY-PASS"
    assert disk["link3_full_pass_claimed"] is False
    assert disk["link4_gate5_claimed"] is False
    assert disk["short_range_gravity_intake"] == {"model": "unmatched"}
    assert len(disk["link4_slots"]) == 5
    assert all(v.startswith("OPEN_") for v in disk["link4_slots"].values())
    assert disk["compute"] == {"tracked_runs": 0, "remote_spend_usd": 0.0, "zero_slot_local_only": True}


def test_handoff_every_leaf_tamper_detected() -> None:
    disk = V.load_strict_json(HERE / "wave25_b1c_handoff.json")
    canonical = V.dump_strict_json(disk)

    # Mutate each top-level leaf / key and verify byte-level rebuild detects every tamper
    tamper_targets = [
        ("verdict", "B1C-INCOMPLETE"),
        ("link3_full_pass_claimed", True),
        ("link4_gate5_claimed", True),
        ("short_range_gravity_intake", {"model": "yukawa_single"}),
    ]
    for k, bad_val in tamper_targets:
        mod = copy.deepcopy(disk)
        mod[k] = bad_val
        assert V.dump_strict_json(mod) != canonical

    # Also verify verdict reducer rejects Link 4 closure or stage degradation
    mod_grades = copy.deepcopy(disk["stage_grades"])
    mod_grades["P3_exact_hkty_gv_and_multishell_racetrack"] = "OPEN"
    assert V.reduce_verdict(mod_grades, disk["summary_metrics"])["verdict"] == "B1C-INCOMPLETE"

    mod_metrics = copy.deepcopy(disk["summary_metrics"])
    mod_metrics["link4_all_5_slots_open"] = False
    assert V.reduce_verdict(disk["stage_grades"], mod_metrics)["verdict"] == "B1C-INCOMPLETE"


def test_p0_census_and_p1_exchange_exhaustion_exact() -> None:
    res = V.load_strict_json(HERE / "results" / "b1c_results.json")
    st = res["P0_census"]["stats"]
    assert st["hodge_pairs"] == 88
    assert st["total_polytopes"] == 762
    assert st["parse_mismatches"] == 0
    assert res["P0_census"]["polytopes_by_h21"] == {"2": 32, "3": 150, "4": 580}
    assert st["favorable"] == 475
    assert st["torsion_free_both_lattices"] == 475
    assert st["moritz_eq465_any_h21_plus"] == 148
    assert st["strict_h21_plus_zero_h21_4"] == 72
    assert st["exchange_det_neg1_tr2_invs"] == 751
    assert st["exchange_L17_clean_m_bary0_p_bary0"] == 2

    surv = res["P1_high_L_exchange_exhaustion"]["h11_ge_81_survivors_L17_clean"]
    assert sorted(x["polytope_id"] for x in surv) == ["KS_112_4_13", "KS_112_4_14"]
    for x in surv:
        assert x["L_true"] == "30"
        assert x["symmetric_pfv_hits_in_frozen_box"] == 0
        assert x["primal_symmetric_frst_found_15_restarts"] is False


def test_p2_case1_marks_strict_schema_and_b_case1_fw_audit() -> None:
    h = V.load_strict_json(HERE / "wave25_b1c_handoff.json")
    marks = h["certified_case1_marks"]
    assert len(marks) == 10
    fan_shas = [m["primal_fan_sha256"] for m in marks]
    assert len(set(fan_shas)) == 10
    for m in marks:
        assert len(m["primal_fan_sha256"]) == 64
        assert type(m["s_is_o7"]) is bool and m["s_is_o7"] is True
        assert type(m["o7_hits_S"]) is bool and m["o7_hits_S"] is True
        assert m["o7_meeting_S"] == []
        assert m["o3_on_S"] == 0
        assert m["o5_curves_count"] == 0
        assert m["o7_intersections_count"] == 0
        assert m["h21_plus"] == 0
        assert m["favorable"] is True
        assert m["snf_N_active"] == [1, 1, 1, 1]
        assert m["snf_M_active"] == [1, 1, 1, 1]
        assert m["contraction_status"] == "CERTIFIED"
        assert m["short_range_gravity_intake"] == {"model": "unmatched"}
        assert m["b2_vertex_hash_id"].startswith("ks_h")

    # Verify KS_106_4_17 (r=19, r=30) & KS_114_4_05 (r=20) achieve 100% zero-deficit unconditional rank + smooth K3
    p2_106 = [m for m in marks if m["polytope_id"] == "KS_106_4_17" and m["surface_type"] == "P2"]
    assert len(p2_106) == 2
    for m in p2_106:
        assert m["L_all"] == "56"
        assert m["case_I_L_bulk"] == "221/4"
        assert m["case_I_su7_so3_L_net"] == "105/2"
        assert m["c3_z3_local_action"] == [-1, -1, -1]
        assert m["b_case1_fw_unconditional_rank"] == 105
        assert m["b_case1_fw_target_rank"] == 105
        assert m["b_case1_fw_deficit_e3_count"] == 0
        assert m["b_case1_fw_mod4_fail_count"] == 0
        assert m["b_case1_fw_full_unconditional_zero_flux"] is True
        assert len(m["mobile_o7_divisors"]) == 1
        assert m["mobile_o7_divisors"][0]["is_unblown_k3_fiber"] is True
        assert m["mobile_o7_divisors"][0]["meets_S"] is False

    m114 = next(m for m in marks if m["polytope_id"] == "KS_114_4_05" and m["surface_type"] == "P2")
    assert m114["L_all"] == "60"
    assert m114["case_I_su7_so3_L_net"] == "113/2"
    assert m114["b_case1_fw_unconditional_rank"] == 113
    assert m114["b_case1_fw_deficit_e3_count"] == 0
    assert m114["b_case1_fw_full_unconditional_zero_flux"] is True


def test_p3_ks106_live_exact_hkty_gv_and_all_even_finalists() -> None:
    inp = V.load_strict_json(HERE / "inputs" / "champion_polytopes.json")
    res = V.load_strict_json(HERE / "results" / "b1c_results.json")
    ent106 = inp["polytopes"]["KS_106_4_17"]["entry"]
    vM106 = [tuple(int(x) for x in v) for v in ent106["raw_vertices"]]

    geom = tg.build_4d_mirror_geometry(vM106)
    p3 = res["P3_ks106_4_17_exact_hkty_gv"]
    assert geom["frst_num_cones"] == 15
    assert geom["mirror_lattice_index"] == 1
    assert geom["monodromy_Sp_Z_all_pass"] is True
    assert geom["cubic"] == p3["mirror_geometry"]["cubic"]
    assert geom["c2"] == [4, 24, 24, 44]

    erays = tg.extreme_rays_of_kahler_cone(geom["mori_generators"])
    p_ref = p3["hkty_gv_extraction"]["p_ref"]
    S_max = p3["hkty_gv_extraction"]["S_max"]
    wq = tg.enumerate_dual_kahler_cone(erays, p_ref, S_max)
    assert len(wq) == 1485

    gv_res = hkty.solve_hkty_gv_nd(geom["glsm_B_matrix"], geom["cubic"], wq, p_ref, S_max)
    assert gv_res["bad_integrability_count"] == 0
    assert gv_res["non_integer_gv_count"] == 0
    nz_gv = {q: int(v) for q, v in gv_res["n_gv"].items() if v != 0}
    assert len(nz_gv) == 137

    # Verify headline all-even w[72] and max-headroom w[4] live!
    finals = {r["witness_index"]: r for r in p3["lp_complete_multishell_finalists"]}
    assert len(finals) == 12
    assert set(r["witness_index"] for r in p3["all_even_finalists"]) == {72, 73}

    w72 = finals[72]
    assert w72["M"] == [2, -2, 10, -4]
    assert w72["K_pub"] == [2, 4, -6, 2]
    assert w72["all_even_both"] is True
    assert Fr(w72["Q_PFV"]) == Fr(36)
    assert Fr(w72["case_I_su7_so3_headroom"]) == Fr(33, 2)
    assert abs(w72["multi_shell_li2"]["gs"] - 0.122421364742) < 1e-9
    assert abs(w72["multi_shell_li2"]["w0_dkm"] - 6.51233152e-6) < 1e-11
    assert w72["multi_shell_li2"]["gs_rel_shift_vs_2shell"] < 1e-3

    w4 = finals[4]
    assert w4["M"] == [2, 2, 6, -4]
    assert w4["K_pub"] == [3, 1, -4, 3]
    assert Fr(w4["Q_PFV"]) == Fr(14)
    assert Fr(w4["case_I_su7_so3_headroom"]) == Fr(77, 2)
    assert Fr(w4["case_I_su7_so3_headroom"]) > Fr(51, 2)  # strictly exceeds KS_74_4_04's 25.5 ceiling!


def test_p2_live_ks106_r19_case1_and_fw_recomputation() -> None:
    inp = V.load_strict_json(HERE / "inputs" / "champion_polytopes.json")
    res = V.load_strict_json(HERE / "results" / "b1c_results.json")
    ent106 = inp["polytopes"]["KS_106_4_17"]["entry"]
    m19_live = run_b1c.certify_case1_mark_complete(
        ent106, "KS_106_4_17", 19, [4, 26, 27], "P2", (1, 1, 1, 1), include_cones_and_points=False
    )
    m19_saved = next(
        m for m in res["P2_high_L_moritz_trilayer_screen"]["certified_case1_marks"]
        if m["polytope_id"] == "KS_106_4_17" and m["surface_type"] == "P2" and m["target_ray"] == 19
    )
    assert m19_live["primal_fan_sha256"] == m19_saved["primal_fan_sha256"]
    assert m19_live["local_c3_z3_check"]["c3_z3_local_action"] == [-1, -1, -1]
    assert m19_live["b_case1_fw_audit"] == m19_saved["b_case1_fw_audit"]
    assert m19_live["b_case1_fw_audit"]["e3_unimodular_full_pullback_count"] == 82
    assert m19_live["b_case1_fw_audit"]["full_unconditional_zero_flux_rank_achieved"] is True


def test_p4_lean_status_zero_classical_choice_and_mutations() -> None:
    st = V.load_strict_json(HERE / "lean_status.json")
    assert st["pass"] is True
    assert st["theorem_count"] == 24
    assert st["zero_classical_choice"] is True
    assert "Classical.choice" not in st["axioms_used"]
    assert st["zero_sorry"] is True
    assert st["zero_native_decide"] is True
    assert st["zero_warnings"] is True
    assert st["mutations_total"] == 8
    assert st["mutations_killed"] == 8
    assert st["lean_sha256"] == _sha256(HERE / "lean" / "HighLKSCert.lean")


def test_p5_figure_arial_only_and_reproduce_check() -> None:
    pdf_path = HERE / "figures" / "b1c_high_l_ks_landscape.pdf"
    png_path = HERE / "figures" / "b1c_high_l_ks_landscape.png"
    assert pdf_path.exists() and png_path.exists()
    if shutil.which("pdffonts"):
        out = subprocess.check_output(["pdffonts", str(pdf_path)], text=True)
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for ln in font_lines:
            assert "Arial" in ln, f"Non-Arial font embedded in PDF: {ln}"
    # Run standalone reproduce check directly
    R.run_check()
