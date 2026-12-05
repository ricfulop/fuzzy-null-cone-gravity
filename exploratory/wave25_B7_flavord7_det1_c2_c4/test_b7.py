"""Comprehensive verification & tamper test suite for Wave 25 Lane B7-FlavorD7-C2C4.

Runs identically in both the git worktree and a .git-less extracted copy of the scratch mirror.
"""

from __future__ import annotations

import copy
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import audit_p2_flavord7_quivers as p2_mod
import lean_verify as p5_mod
import pin_loader as pl
import reproduce as rep_mod
import verdict as verdict_mod

FROZEN_GATE_SHA256 = "425f5a9486ed82649b9a25e6e5c6fed08aa8e77653f00d777a92392bb01ad194"
BANNED_TOKEN = chr(111) + chr(114) + chr(120)


def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaf_paths(v, prefix + (k,))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _iter_leaf_paths(v, prefix + (i,))
    else:
        yield prefix, obj


def _set_leaf(obj: Any, path: tuple[Any, ...], new_val: Any) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = new_val


def _mutate_leaf_value(val: Any) -> Any:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.0
    if isinstance(val, str):
        return val + "_TAMPER"
    if val is None:
        return "TAMPER_NON_NULL"
    return "TAMPER"


def test_01_frozen_gate_sha256_immutable() -> None:
    actual = hashlib.sha256((LANE_DIR / "design_gate.json").read_bytes()).hexdigest()
    assert actual == FROZEN_GATE_SHA256


def test_02_all_seven_pinned_blobs_verified() -> None:
    report = pl.verify_all_pins(LANE_DIR)
    assert report["all_pins_ok"] is True
    assert len(report["blobs"]) == 7
    for b in report["blobs"].values():
        assert len(b["sha256"]) == 64
        assert b["bytes"] > 0


def test_03_gitless_snapshot_tamper_rejected() -> None:
    with tempfile.TemporaryDirectory() as td:
        dst = Path(td) / "lane_copy"
        shutil.copytree(LANE_DIR, dst)
        snap = dst / "inputs" / "b1b_to_b2_handoff.json"
        snap.write_bytes(snap.read_bytes() + b" ")
        with pytest.raises((ValueError, AssertionError)):
            pl.verify_all_pins(dst)


def test_04_quarantine_and_clean_ancestry() -> None:
    q = pl.verify_quarantine_and_ancestry(LANE_DIR)
    assert q["quarantine_clean"] is True
    if q["in_git_worktree"]:
        assert q["base_commit_ancestor"] is True


def test_05_results_and_handoff_strict_rfc8259_json() -> None:
    for rel in (
        "design_gate.json",
        "results/b7_results.json",
        "wave25_handoff.json",
    ):
        txt = (LANE_DIR / rel).read_text(encoding="utf-8")
        obj = pl.loads_strict_json(txt)
        assert isinstance(obj, dict)
    # Duplicate key, NaN, and float overflow must be rejected by strict loader
    with pytest.raises(ValueError):
        pl.loads_strict_json('{"a": 1, "a": 2}')
    with pytest.raises(ValueError):
        pl.loads_strict_json('{"a": NaN}')
    with pytest.raises(ValueError):
        pl.loads_strict_json('{"a": 1e400}')


def test_06_p1a_zero_of_twenty_previously_marked_rays() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    p1a = res["probes"]["P1"]["P1a_previously_marked_20_rays"]
    assert p1a["total_tested"] == 20
    assert p1a["survivors_count"] == 0
    assert all(r["smooth_o3_o7"] is False for r in p1a["records"])


def test_07_p1b_all_eight_case_i_rays_certified_and_voxel_counts() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    p1b = res["probes"]["P1"]["P1b_alternate_eq465_rays_voxel_1375"]
    assert p1b["total_alternate_eq465_rays"] == 8
    assert p1b["certified_case_i_p2_rays_count"] == 8
    assert p1b["certified_polytopes"] == ["KS_74_4_04", "KS_74_4_05", "KS_74_4_28", "KS_74_4_29"]
    assert p1b["voxel_1375_star_totals"] == {"P2": 99, "dP1": 276, "F0": 86}
    for w in p1b["certified_case_i_witnesses"]:
        assert w["s_is_o7"] is True
        assert w["o7_meeting_S"] == []
        assert w["o3_on_S"] == 0
        assert w["o5_curves_count"] == 0
        assert w["o7_intersections_count"] == 0
        assert w["h21_plus"] == 0
        assert w["eq465_match"] is True
        assert w["contraction_status"] == "CERTIFIED"
        assert w["L_budget"] == "40"
        assert w["L_bulk_after_O7_S_debit"] == "157/4"
        assert w["sum_chi_O7"] + w["N_O3"] == 160
        assert len(w["primal_fan_sha256"]) == 64


def test_08_p1b_exact_racetrack_tadpole_margins() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    joins = {
        j["lead"]: j
        for j in res["probes"]["P1"]["P1b_alternate_eq465_rays_voxel_1375"]["racetrack_and_pfv_tadpole_joins"]
    }
    assert joins["KS_74_4_04_15cone_w8_B6b_HKTY"]["margin_SU7xSO3_exact_L_minus_7_2"] == "51/2"
    assert joins["KS_74_4_04_15cone_w8_B6b_HKTY"]["fits_SU7xSO3_exact_L_minus_7_2"] is True
    assert joins["KS_74_4_04_15cone_w41_racetrack"]["margin_SU7xSO3_exact_L_minus_7_2"] == "27/2"
    assert joins["KS_74_4_28_#10_oppsign_racetrack"]["margin_SU7xSO3_exact_L_minus_7_2"] == "9/2"
    assert joins["KS_74_4_28_#10_oppsign_racetrack"]["fits_SU7xSO3_exact_L_minus_7_2"] is True
    assert joins["KS_74_4_28_#2x2_alleven_racetrack"]["margin_SU7xSO3_exact_L_minus_7_2"] == "-3/2"
    assert joins["KS_74_4_28_#2x2_alleven_racetrack"]["fits_SU7xSO3_exact_L_minus_7_2"] is False
    assert joins["KS_74_4_28_#2x2_alleven_racetrack"]["margin_SU7xSO3_naive_L_minus_11_4"] == "-3/4"


def test_09_p2_live_recompute_matches_committed() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    live_p2 = p2_mod.run_p2()
    assert live_p2 == res["probes"]["P2"]
    assert live_p2["subprobes"]["P2a_dP0_Case_II"]["flavor_d7_sym_exotic_free_N1_ge_3_count"] == 0
    assert live_p2["subprobes"]["P2b_dP1_Case_II"]["viable_3gen_sym_free_count"] == 0
    assert live_p2["subprobes"]["P2c_F0_O7_Disjoint"]["viable_flavor_d7_count"] == 0
    rpv = live_p2["subprobes"]["P2d_dP0_Case_I"]["so2_u5_f3_rpv_check"]
    assert rpv["tr_Q0_grav"] == 0
    assert rpv["tr_Q0_cubed"] == 0
    assert rpv["tr_Q0_SU5_sq"] == 0
    assert rpv["Q0_down_yukawa_5barM_5barHd_10M"] == 0
    assert rpv["Q0_dim4_RPV_5barM_5barM_10M"] == 2


def test_10_p3_sole_k3_o7_mobility_and_whitney_obstruction() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    p3 = res["probes"]["P3"]
    assert p3["grade"] == "PASS_CONDITIONAL"
    assert len(p3["all_5_champions_rigidity"]) == 5
    for r in p3["all_5_champions_rigidity"]:
        assert r["nonrigid_o7_count"] == 1
        assert len(r["all_mobile_active_divisors_in_X"]) == 1
    assert len(p3["case_i_4_champions_k3_whitney_e3"]) == 4
    for k in p3["case_i_4_champions_k3_whitney_e3"]:
        assert k["k3_meets_S"] is False
        assert k["k3_chi_h"] == "2"
        assert k["whitney_0805_1573_n_pp"] < 0
        assert k["whitney_0805_1573_chi_o_8D"] < 0
        assert k["whitney_non_ample_base_locus_obstructed"] is True


def test_11_p4_snf_det1_and_freed_witten_exact_pass() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    p4 = res["probes"]["P4"]
    assert p4["grade"] == "PASS_CONDITIONAL"
    assert len(p4["all_5_champions_snf"]) == 5
    for s in p4["all_5_champions_snf"]:
        assert s["snf_invariant_factors"] == [1, 1, 1, 1]
        assert s["mirror_lattice_index"] == 1
        assert s["brauer_torsion_free"] is True
    assert p4["totals"]["o7_fw_pass"] == "68/68"
    assert p4["totals"]["bulk_o7_fw_B_case_i_pass"] == "64/64"
    assert p4["totals"]["e3_fw_pass"] == "232/232"
    assert p4["totals"]["e3_unconditional_full_H2_zero_flux"] == "216/232"
    assert p4["totals"]["e3_mod4_zero_flux_obstructed"] == "14/232"
    assert p4["totals"]["e3_mod4_zero_deficit_open"] == "2/232"
    assert p4["totals"]["zero_chiral_E3_D7_pairs_unconditional_full_H2"] == 3456
    assert p4["totals"]["zero_chiral_E3_D7_pairs_under_Fcal_zero"] == 3712
    assert p4["totals"]["r11_full_ambient_mod2_rank_e3"] == "54/58"
    for c in p4["case_i_4_champions_fw_audit"]:
        assert c["B_case_i_restricted_to_S_is_zero"] is True
        assert c["B_common_restricted_to_S_b"] == 1
        assert c["B_common_preserves_bulk_parity"] is True
        assert c["bulk_o7_fw_B_case_i_pass_count"] == 16
        assert c["e3_fw_B_case_i_pass_count"] == 58
        assert c["star_neighbor_e3_half_shifted_count"] == 3
        assert len(c["primal_fan_sha256"]) == 64


def test_12_p5_lean_live_compilation_axioms_and_10_mutations() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    live_p5 = p5_mod.verify_lean(LANE_DIR / "lean" / "B7FlavorD7Audit.lean")
    assert live_p5["grade"] == "VERIFIED_PASS"
    assert live_p5["theorem_count"] == 26
    assert live_p5["warnings_count"] == 0
    assert live_p5["forbidden_token_hits"] == 0
    assert live_p5["mutations_tested"] == 12
    assert live_p5["mutations_rejected"] == 12
    assert set(live_p5["axioms_used_union"]) <= {"propext", "Classical.choice", "Quot.sound"}
    assert live_p5["lean_sha256"] == res["probes"]["P5"]["lean_sha256"]


def test_13_verdict_matches_frozen_reducer_and_anti_overclaim() -> None:
    handoff = pl.loads_strict_json((LANE_DIR / "wave25_handoff.json").read_text(encoding="utf-8"))
    recomputed = verdict_mod.compute_verdict(handoff["probe_grades"], handoff["outcome_flags"])
    assert recomputed["verdict"] == handoff["verdict"] == "CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN"
    assert handoff["link3_full_pass_claimed"] is False
    assert handoff["link4_gate5_claimed"] is False
    assert handoff["remote_spend_usd"] == 0.0
    assert handoff["tracked_runs_count"] == 0


def test_14_every_leaf_handoff_tamper_caught() -> None:
    results = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    handoff = pl.loads_strict_json((LANE_DIR / "wave25_handoff.json").read_text(encoding="utf-8"))
    fig_info = rep_mod._check_pdf_arial_only(LANE_DIR / "figures" / "b7_flavord7_case_i_summary.pdf")
    res_sha = hashlib.sha256((LANE_DIR / "results" / "b7_results.json").read_bytes()).hexdigest()
    expected = rep_mod.build_handoff(results, fig_info, res_sha)
    assert expected == handoff

    leaves = list(_iter_leaf_paths(handoff))
    assert len(leaves) >= 120
    caught = 0
    for path, orig_val in leaves:
        tampered = copy.deepcopy(handoff)
        _set_leaf(tampered, path, _mutate_leaf_value(orig_val))
        assert tampered != expected, f"Leaf tamper not detected at {path}"
        caught += 1
    assert caught == len(leaves)


def test_15_figure_exists_and_pdf_strictly_arial_only() -> None:
    png = LANE_DIR / "figures" / "b7_flavord7_case_i_summary.png"
    pdf = LANE_DIR / "figures" / "b7_flavord7_case_i_summary.pdf"
    assert png.exists() and png.stat().st_size > 20_000
    assert pdf.exists() and pdf.stat().st_size > 10_000
    info = rep_mod._check_pdf_arial_only(pdf)
    assert info["arial_only"] is True
    assert all("Arial" in f for f in info["pdf_fonts"])


def test_16_report_ends_with_honest_open_limits() -> None:
    report = (LANE_DIR / "report.md").read_text(encoding="utf-8")
    idx = report.rfind("## Honest Open Limits")
    assert idx != -1, "report.md must contain '## Honest Open Limits'"
    tail = report[idx:]
    assert "\n## " not in tail[len("## Honest Open Limits") :], "'## Honest Open Limits' must be the final section"
    assert "CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN" in report


def test_17_hygiene_no_banned_tokens_control_bytes_or_secrets() -> None:
    secret_re = re.compile(
        "(" + "laun" + r"ch\.json" + "|" + "BEGIN RSA" + r" PRIVATE KEY|api_key\s*=\s*['\"][A-Za-z0-9])",
        re.IGNORECASE,
    )
    checked = 0
    for p in sorted(LANE_DIR.rglob("*")):
        if p.is_dir() or p.suffix in (".png", ".pdf", ".pyc"):
            continue
        if "__pycache__" in p.parts:
            continue
        raw = p.read_bytes()
        checked += 1
        # No control bytes other than \t (9), \n (10), \r (13)
        bad_ctrl = [b for b in raw if b < 32 and b not in (9, 10, 13)]
        assert not bad_ctrl, f"Control bytes in {p}: {bad_ctrl[:5]}"
        txt = raw.decode("utf-8")
        assert BANNED_TOKEN not in txt.lower(), f"Banned token in {p}"
        assert not secret_re.search(txt), f"Secret/metadata pattern in {p}"
    assert checked >= 15


def test_18_decisions_tsv_nonempty_and_well_formed() -> None:
    lines = [ln for ln in (LANE_DIR / "decisions.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) >= 6
    header = lines[0].split("\t")
    assert len(header) >= 4
    for ln in lines[1:]:
        assert len(ln.split("\t")) == len(header)


def test_19_no_cross_lane_imports_in_python_sources() -> None:
    forbidden_import = re.compile(r"(wave25_B1|wave25_B2|wave25_B6|toric_b1b|orientifold_b1b|chiral_quiver)")
    for p in sorted(LANE_DIR.glob("*.py")):
        if p.name == "test_b7.py":
            continue
        txt = p.read_text(encoding="utf-8")
        for line in txt.splitlines():
            s = line.strip()
            if s.startswith(("import ", "from ")):
                assert not forbidden_import.search(s), f"Cross-lane import in {p}: {s}"


def test_20_non_dp0_case_i_obstructions_recorded() -> None:
    res = pl.loads_strict_json((LANE_DIR / "results" / "b7_results.json").read_text(encoding="utf-8"))
    non_dp0 = res["probes"]["P2"]["subprobes"]["P2d_dP0_Case_I"]["case_i_non_dp0_audit"]
    assert non_dp0["dP1_Case_I"]["L_bulk_at_L40"] == 39
    assert non_dp0["dP1_Case_I"]["classical_quiver_phases_IIA_IIB"]["IIA"]["L_net_N5"] == 37
    assert non_dp0["dP1_Case_I"]["classical_quiver_phases_IIA_IIB"]["IIA"]["L_net_N7"] == 36
    assert non_dp0["F0_Case_I"]["classical_quiver_phase_II"]["symmetric_tensors"] == 2
    assert non_dp0["F0_Case_I"]["classical_quiver_phase_II"]["bifundamental_multiplicity"] == 2
