"""Tests for Task C6: reproduce.py --check, wave25_b8c_handoff.json, figures, & every-leaf tamper suite."""
from __future__ import annotations

import copy
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from reproduce import FROZEN_EXACT_SHAS, LANE_DIR, _check_pdf_fonts, _check_png_dpi, run_check
from verdict import dumps_strict_json, loads_strict_json


def test_c6_genuine_check_passes_and_figures_valid() -> None:
    res = run_check(LANE_DIR, skip_lean_mutants=True)
    assert res["status"] == "CHECK_PASS"
    assert res["verdict_04"] == "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
    assert res["verdict_106"] == "FLUX_BOUND_AND_CONTROLS_CONDITIONAL"

    dpi = _check_png_dpi(LANE_DIR / "figures" / "b8c_flux_alpha_prime_landscape.png", min_dpi=300)
    assert dpi == (300, 300)
    fonts = _check_pdf_fonts(
        LANE_DIR / "figures" / "b8c_flux_alpha_prime_landscape.pdf",
        {"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"},
    )
    assert set(fonts) <= {"ArialMT", "Arial-BoldMT"}


def test_c6_every_leaf_tamper_and_anti_laundering_refused(tmp_path: Path) -> None:
    """Every-leaf tamper + rebuilt-handoff anti-laundering test in an isolated temp copy."""
    iso = tmp_path / "b8c_iso"
    shutil.copytree(LANE_DIR, iso, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".git"))

    # Genuine isolated copy passes cleanly (fast pass without repeating Lean compile on every tamper case)
    assert run_check(iso, verify_lean_compile=False)["status"] == "CHECK_PASS"

    handoff_path = iso / "wave25_b8c_handoff.json"
    orig_handoff = handoff_path.read_text(encoding="utf-8")
    base_h = loads_strict_json(orig_handoff)

    # 1. Tamper every single leaf inside summary_metrics (17 leaves) -> must fail closed in <10ms each
    for key in list(base_h["summary_metrics"]):
        mut = copy.deepcopy(base_h)
        val = mut["summary_metrics"][key]
        mut["summary_metrics"][key] = (val + 1) if type(val) is int else f"{val}_tampered"
        handoff_path.write_text(dumps_strict_json(mut), encoding="utf-8")
        with pytest.raises(RuntimeError):
            run_check(iso, verify_lean_compile=False)

    # 2. Tamper every artifact_sha256s leaf (19 leaves) -> must fail closed
    for art in list(base_h["artifact_sha256s"]):
        mut = copy.deepcopy(base_h)
        mut["artifact_sha256s"][art] = "0" * 64
        handoff_path.write_text(dumps_strict_json(mut), encoding="utf-8")
        with pytest.raises(RuntimeError):
            run_check(iso, verify_lean_compile=False)

    # 3. Tamper every upstream_pin_shas leaf (15 leaves) -> must fail closed
    for up in list(base_h["upstream_pin_shas"]):
        mut = copy.deepcopy(base_h)
        mut["upstream_pin_shas"][up] = "f" * 64
        handoff_path.write_text(dumps_strict_json(mut), encoding="utf-8")
        with pytest.raises(RuntimeError):
            run_check(iso, verify_lean_compile=False)

    # 4. Tamper top-level flags, budget, verdicts, task_status, physics_gates, figure_checks
    top_mutations = [
        ("link3_full_pass_claimed", True),
        ("link4_day0_pass_claimed", True),
        ("alpha_prime_gv_control_certified", True),
    ]
    for fld, new_val in top_mutations:
        mut = copy.deepcopy(base_h)
        mut[fld] = new_val
        handoff_path.write_text(dumps_strict_json(mut), encoding="utf-8")
        with pytest.raises(RuntimeError):
            run_check(iso, verify_lean_compile=False)

    mut_b = copy.deepcopy(base_h)
    mut_b["compute_budget"]["remote_spend_usd"] = 1
    handoff_path.write_text(dumps_strict_json(mut_b), encoding="utf-8")
    with pytest.raises(RuntimeError):
        run_check(iso, verify_lean_compile=False)

    mut_v = copy.deepcopy(base_h)
    mut_v["verdict_ks74_04"]["verdict"] = "FULL_B8C_FLUX_AND_ALPHA_PRIME_CERTIFIED"
    handoff_path.write_text(dumps_strict_json(mut_v), encoding="utf-8")
    with pytest.raises(RuntimeError):
        run_check(iso, verify_lean_compile=False)

    mut_t = copy.deepcopy(base_h)
    mut_t["task_status"]["C6_figures_reproduce_check_and_tamper_suite"] = "PENDING"
    handoff_path.write_text(dumps_strict_json(mut_t), encoding="utf-8")
    with pytest.raises(RuntimeError):
        run_check(iso, verify_lean_compile=False)

    mut_g = copy.deepcopy(base_h)
    mut_g["physics_gates"]["kklt_stabilized_chamber_passed_controls"] = True
    handoff_path.write_text(dumps_strict_json(mut_g), encoding="utf-8")
    with pytest.raises((RuntimeError, ValueError)):
        run_check(iso, verify_lean_compile=False)

    mut_fig = copy.deepcopy(base_h)
    mut_fig["figure_checks"]["png_dpi"] = [150, 150]
    handoff_path.write_text(dumps_strict_json(mut_fig), encoding="utf-8")
    with pytest.raises(RuntimeError):
        run_check(iso, verify_lean_compile=False)

    handoff_path.write_text(orig_handoff, encoding="utf-8")

    # 5. Anti-laundering test: tamper a result JSON AND update handoff SHA to match!
    # reproduce.py --check MUST STILL FAIL because it recomputes C1-C4 from pinned sources.
    c3_path = iso / "results" / "c3_bbhl_alpha_prime_control.json"
    orig_c3 = c3_path.read_text(encoding="utf-8")
    c3_mut = loads_strict_json(orig_c3)
    c3_mut["expects_from_B8c_ks74_04"][0]["alpha_prime_gv_control_certified"] = True
    c3_path.write_text(dumps_strict_json(c3_mut), encoding="utf-8")
    mut_h = copy.deepcopy(base_h)
    import hashlib
    mut_h["artifact_sha256s"]["results/c3_bbhl_alpha_prime_control.json"] = hashlib.sha256(c3_path.read_bytes()).hexdigest()
    handoff_path.write_text(dumps_strict_json(mut_h), encoding="utf-8")
    with pytest.raises(RuntimeError):
        run_check(iso, verify_lean_compile=False)
    c3_path.write_text(orig_c3, encoding="utf-8")
    handoff_path.write_text(orig_handoff, encoding="utf-8")

    # 6. Frozen Task-0 / AMD-01 mutation check
    for fname in FROZEN_EXACT_SHAS:
        fpath = iso / fname
        orig_f = fpath.read_text(encoding="utf-8")
        fpath.write_text(orig_f + "\n", encoding="utf-8")
        with pytest.raises(RuntimeError):
            run_check(iso, verify_lean_compile=False)
        fpath.write_text(orig_f, encoding="utf-8")

    # 7. CLI subprocess smoke check on isolated copy
    proc = subprocess.run(
        [sys.executable, "-B", str(iso / "reproduce.py"), "--check", "--skip-lean-mutants"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "REPRODUCE CHECK OK" in proc.stdout
