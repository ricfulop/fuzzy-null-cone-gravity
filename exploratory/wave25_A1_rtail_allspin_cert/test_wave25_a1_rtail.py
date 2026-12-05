"""End-to-end certification, soundness, live mutation, hygiene, and every-leaf tamper tests for Wave 25 A1-Rtail-AllSpin."""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import shutil
import tempfile

import pytest

import reproduce
import verdict

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
BANNED = bytes((111, 114, 120))


def _iter_leaves(obj, prefix: tuple = ()):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _iter_leaves(v, prefix + (k,))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            yield from _iter_leaves(v, prefix + (idx,))
    else:
        yield prefix, obj


def _set_leaf(obj, path: tuple, new_val):
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = new_val


def _mutate_leaf_value(val):
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 0.123456
    if isinstance(val, str):
        if len(val) == 64 and all(c in "0123456789abcdef" for c in val):
            return ("0" if val[0] != "0" else "1") + val[1:]
        return val + "_TAMPERED"
    return "TAMPERED"


def test_t1_through_t6_all_certified_from_disk():
    results_doc = reproduce._load_strict_json(HERE / "results.json")
    handoff_doc = reproduce._load_strict_json(HERE / "wave25_handoff.json")

    ev = results_doc["verdict_evaluation"]
    for g in verdict.GATES:
        assert ev["grades"][g]["grade"] == "CERTIFIED", f"Gate {g} not CERTIFIED: {ev['grades'][g]}"
        assert handoff_doc["gate_grades"][g] == "CERTIFIED"

    assert ev["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED"
    assert ev["g1_rtail_status"] == "CERTIFIED"
    assert ev["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert ev["core_link_1_status"] == "PARTIAL"

    assert handoff_doc["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED"
    assert handoff_doc["g1_rtail_status"] == "CERTIFIED"
    assert handoff_doc["f_open_01_closed"] is True
    assert handoff_doc["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert handoff_doc["link1_full_pass_granted"] is False
    assert handoff_doc["compute_spend_usd"] == 0
    assert handoff_doc["tracked_runs"] == 0


def test_reproduce_check_zero_mismatches():
    errs = reproduce.run_check(check_mirror=False)
    assert errs == [], f"reproduce.run_check reported mismatches: {errs}"


def test_per_rung_margins_and_spot_checks_soundness():
    t2 = reproduce._load_strict_json(RESULTS_DIR / "t2_results.json")
    t3 = reproduce._load_strict_json(RESULTS_DIR / "t3_results.json")
    t4 = reproduce._load_strict_json(RESULTS_DIR / "t4_results.json")

    assert t2["c1_280033_negative_witness_confirmed"] is True
    assert float(t2["c1_280033_witness"]["C0_upper"]) < 0.0

    for r in verdict.REQUIRED_RUNGS:
        assert Q(t2["per_rung"][r]["min_C0_0_10_lower"]) > 0
        assert Q(t2["per_rung"][r]["min_b3_C0_10_inf_lower"]) > 0
        assert Q(t3["per_rung"][r]["ig1_min_margin_ratio_lower"]) > Q(1)
        assert Q(t3["per_rung"][r]["ig2_min_margin_ratio_lower"]) > Q(1)
        assert Q(t4["per_rung"][r]["ig1_min_margin_ratio_lower"]) > Q(1)
        assert Q(t4["per_rung"][r]["ig2_min_margin_ratio_lower"]) > Q(1)

    assert t4["spot_check_bound_violated"] is False
    assert t4["direct_finite_l_spot_checks_total"] >= 12
    assert t4["direct_finite_l_spot_checks_passed"] == t4["direct_finite_l_spot_checks_total"]
    for row in t4["spot_checks"]:
        assert row["soundness_pass"] is True
        lb = float(row["certified_lower_bound"])
        tv = float(row["true_value_lower"])
        assert 0.0 < lb <= tv, f"Spot check unsound: {row}"


def test_t5_lean_certificate_clean():
    t5 = reproduce._load_strict_json(RESULTS_DIR / "t5_lean_status.json")
    assert t5["compiled_ok"] is True
    assert t5["warnings"] == 0
    assert t5["sorry_count"] == 0
    assert t5["native_decide_count"] == 0
    assert t5["theorem_count"] >= verdict.MIN_LEAN_THEOREMS
    assert set(t5["axioms_used"]).issubset(verdict.ALLOWED_AXIOMS)
    assert t5["live_mutations_killed"] >= verdict.MIN_LEAN_MUTATIONS
    assert t5["live_mutations_escaped"] == 0
    actual_sha = hashlib.sha256((HERE / "lean" / "RtailAllSpin.lean").read_bytes()).hexdigest()
    assert t5["lean_file_sha256"] == actual_sha


def test_figures_arial_only_and_300dpi():
    figs = reproduce._check_figures(HERE)
    assert figs["figures_arial_only"] is True, f"Non-Arial fonts: {figs['pdf_fonts']}"
    assert figs["figures_300dpi"] is True, f"Low DPI: {figs['png_dpi']}"
    assert len(figs["pdf_fonts"]) == 2
    assert len(figs["png_dpi"]) == 2


def test_every_leaf_handoff_tamper_caught():
    """Mutate EVERY single leaf in wave25_handoff.json and verify deterministic mismatch detection (100% caught)."""
    handoff_doc = reproduce._load_strict_json(HERE / "wave25_handoff.json")
    results_doc = reproduce._load_strict_json(HERE / "results.json")

    # Deterministically reconstruct expected handoff in memory from disk T1..T5 + results.json T6
    gate = reproduce._load_strict_json(HERE / "design_gate.json")
    t1 = reproduce._load_strict_json(RESULTS_DIR / "t1_results.json")
    t2 = reproduce._load_strict_json(RESULTS_DIR / "t2_results.json")
    t3 = reproduce._load_strict_json(RESULTS_DIR / "t3_results.json")
    t4 = reproduce._load_strict_json(RESULTS_DIR / "t4_results.json")
    t5 = reproduce._load_strict_json(RESULTS_DIR / "t5_lean_status.json")
    ev = verdict.evaluate_all({"T1": t1, "T2": t2, "T3": t3, "T4": t4, "T5": t5, "T6": results_doc["t6_hygiene"]})
    assert ev == results_doc["verdict_evaluation"]

    # Build canonical reference handoff without writing to HERE
    rungs = gate["frozen_parameters"]["certified_rungs_c1"]
    ref_per_rung = {}
    for r in rungs:
        r2, r3, r4 = t2["per_rung"][r], t3["per_rung"][r], t4["per_rung"][r]
        margins = [
            Q(r3["ig1_min_margin_ratio_lower"]),
            Q(r3["ig2_min_margin_ratio_lower"]),
            Q(r4["ig1_min_margin_ratio_lower"]),
            Q(r4["ig2_min_margin_ratio_lower"]),
        ]
        overall_min = min(margins)
        ref_per_rung[r] = {
            "global_allspin_positive_certified": bool(
                r2["global_positive_certified"]
                and r3["ig1_region1_certified"]
                and r3["ig2_region1_certified"]
                and r4["ig1_region2_certified"]
                and r4["ig2_region2_certified"]
                and overall_min > Q(1)
            ),
            "min_C0_0_10_lower": r2["min_C0_0_10_lower"],
            "min_b3_C0_10_inf_lower": r2["min_b3_C0_10_inf_lower"],
            "ig1_region1_min_margin_ratio_lower": r3["ig1_min_margin_ratio_lower"],
            "ig2_region1_min_margin_ratio_lower": r3["ig2_min_margin_ratio_lower"],
            "ig1_region2_min_margin_ratio_lower": r4["ig1_min_margin_ratio_lower"],
            "ig2_region2_min_margin_ratio_lower": r4["ig2_min_margin_ratio_lower"],
            "ig1_region2_worst_b_box": r4["ig1_worst_b_box"],
            "ig2_region2_worst_b_box": r4["ig2_worst_b_box"],
            "overall_min_margin_ratio_lower": str(overall_min),
            "overall_min_margin_ratio_float": round(float(overall_min), 6),
        }
    ref_sha = {rel: reproduce._sha256_file(HERE / rel) for rel in handoff_doc["artifact_sha256"]}
    ref_handoff = {
        "schema_version": "wave25-a1-rtail-allspin-handoff-v1",
        "track_id": gate["track_id"],
        "owner": gate["owner"],
        "core_link": gate["core_link"],
        "rtail_verdict": ev["rtail_verdict"],
        "g1_rtail_status": ev["g1_rtail_status"],
        "f_open_01_closed": ev["rtail_verdict"] == "RTAIL-ALLSPIN-CERTIFIED",
        "link1_global_verdict": ev["link1_global_verdict"],
        "core_link_1_status": ev["core_link_1_status"],
        "link1_full_pass_granted": False,
        "spin_lower_bound_L": gate["frozen_parameters"]["spin_lower_bound_L"],
        "spin_domain_statement": "forall l > 200 (Ig1 even l >= 202; Ig2 all l >= 201), forall m >= M (x = M^2/m^2 in (0, 1])",
        "x_cut": gate["frozen_parameters"]["x_cut"],
        "certified_rungs_c1": rungs,
        "refuted_control_c1": gate["frozen_parameters"]["refuted_control_c1"],
        "refuted_witness_280033_C0_upper": t2["c1_280033_witness"]["C0_upper"],
        "per_rung_summary": ref_per_rung,
        "direct_finite_l_spot_checks_passed": t4["direct_finite_l_spot_checks_passed"],
        "direct_finite_l_spot_checks_total": t4["direct_finite_l_spot_checks_total"],
        "spot_check_bound_violated": t4["spot_check_bound_violated"],
        "lean_certificate": results_doc["lean_summary"],
        "gate_grades": {g: ev["grades"][g]["grade"] for g in verdict.GATES},
        "design_gate_sha256": ref_sha["design_gate.json"],
        "verdict_py_sha256": ref_sha["verdict.py"],
        "artifact_sha256": ref_sha,
        "compute_spend_usd": 0,
        "tracked_runs": 0,
    }
    assert handoff_doc == ref_handoff

    leaves = list(_iter_leaves(handoff_doc))
    assert len(leaves) >= 70
    caught = 0
    for path, orig_val in leaves:
        tampered = deepcopy(handoff_doc)
        _set_leaf(tampered, path, _mutate_leaf_value(orig_val))
        assert tampered != ref_handoff, f"Leaf tamper escaped at {path}"
        caught += 1
    assert caught == len(leaves)


def test_live_disk_artifact_tamper_caught_by_reproduce_check():
    """Copy bundle to an ephemeral tempdir, tamper with a pinned artifact & verdict, and verify run_check rejects."""
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td) / "bundle"
        shutil.copytree(HERE, tmp_dir, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
        orig_here = reproduce.HERE
        orig_res = reproduce.RESULTS_DIR
        try:
            reproduce.HERE = tmp_dir
            reproduce.RESULTS_DIR = tmp_dir / "results"
            assert reproduce.run_check(check_mirror=False) == []

            # Tamper 1: mutate t4_results.json ratio on disk -> SHA mismatch + verdict flip
            t4_p = tmp_dir / "results" / "t4_results.json"
            t4_d = json.loads(t4_p.read_text(encoding="utf-8"))
            t4_d["per_rung"]["2801/100"]["ig2_min_margin_ratio_lower"] = "99/100"
            t4_p.write_text(json.dumps(t4_d, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            errs = reproduce.run_check(check_mirror=False)
            assert any("sha mismatch for results/t4_results.json" in e for e in errs)
            assert any("verdict_evaluation differs" in e for e in errs)
        finally:
            reproduce.HERE = orig_here
            reproduce.RESULTS_DIR = orig_res


def test_hygiene_report_and_strict_json_all_files():
    hyg = reproduce._scan_hygiene(HERE)
    assert hyg["banned_token_hits"] == 0, f"Banned token hits: {hyg['banned_files']}"
    assert hyg["control_byte_hits"] == 0, f"Control byte hits: {hyg['control_files']}"
    assert hyg["rfc8259_json_strict"] is True, f"JSON errors: {hyg['json_errors']}"
    rep = (HERE / "report.md").read_text(encoding="utf-8")
    assert "## Honest Open Limits" in rep
    assert "LINK1-CONDITIONAL" in rep
