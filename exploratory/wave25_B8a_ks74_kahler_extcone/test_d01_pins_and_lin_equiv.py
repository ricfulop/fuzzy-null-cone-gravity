"""Tests for D01: frozen-pin custody, strict RFC-8259 JSON, and Probe K2a all-11/11 exact LP."""

from __future__ import annotations

import shutil
import sys
from fractions import Fraction
from pathlib import Path

import pytest

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

import pin_loader as pl
import probe_k2a_lin_equiv as k2a


def test_strict_json_rejects_dups_constants_overflow_and_underflow() -> None:
    assert pl.strict_json_loads('{"a": 0.0, "b": -0.0, "c": 1.25}') == {"a": 0.0, "b": -0.0, "c": 1.25}
    with pytest.raises(ValueError, match="Duplicate"):
        pl.strict_json_loads('{"a": 1, "a": 2}')
    for bad in ('{"x": NaN}', '{"x": Infinity}', '{"x": -Infinity}', '{"x": 1e400}', '{"x": 1e-400}', '{"x": -5e-325}'):
        with pytest.raises(ValueError):
            pl.strict_json_loads(bad)


def test_six_frozen_pins_verified_and_tamper_rejected(tmp_path: Path) -> None:
    gate, blobs, audit = pl.verify_and_load_pinned_inputs(LANE_DIR)
    assert audit["all_pins_verified"] is True
    assert audit["verified_pins_count"] == 6
    assert set(blobs.keys()) == set(gate["pinned_upstream_blobs"].keys())
    assert audit["frozen_design_gate_sha256"] == pl.FROZEN_DESIGN_GATE_SHA256
    assert audit["frozen_verdict_py_sha256"] == pl.FROZEN_VERDICT_PY_SHA256

    # Copy to a .git-less temp folder and verify clean pass without git
    copy_dir = tmp_path / "gitless_lane"
    shutil.copytree(LANE_DIR, copy_dir, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    _, _, gitless_audit = pl.verify_and_load_pinned_inputs(copy_dir)
    assert gitless_audit["all_pins_verified"] is True
    assert gitless_audit["ancestry"]["in_git_repo"] is False

    # Mutate one vendored snapshot by 1 space -> MUST FAIL even in .git-less copy
    target_snap = copy_dir / "inputs" / "b7_wave25_handoff.json"
    target_snap.write_bytes(target_snap.read_bytes() + b" ")
    with pytest.raises(ValueError, match="mismatch"):
        pl.verify_and_load_pinned_inputs(copy_dir)

    # Restore snapshot, mutate design_gate.json itself -> MUST FAIL (defeats rebind bypass)
    shutil.copy2(LANE_DIR / "inputs" / "b7_wave25_handoff.json", target_snap)
    gate_copy = copy_dir / "design_gate.json"
    gate_copy.write_bytes(gate_copy.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="Frozen design_gate.json"):
        pl.verify_and_load_pinned_inputs(copy_dir)


def test_quarantine_requires_strict_rc_1_and_rejects_missing_object_rc128() -> None:
    """Regression for @swift-basalt #3885: quarantine check must require strict rc==1 and fail closed on rc==128."""
    gate = pl.load_frozen_gate(LANE_DIR)
    anc = pl.verify_ancestry_and_quarantine(gate, LANE_DIR)
    if anc["in_git_repo"]:
        assert all(rc == 1 for rc in anc["quarantine_rc"].values())
        bad_gate = dict(gate)
        bad_gate["quarantined_commits_forbidden_ancestors"] = ["deadbeefdeadbeefdeadbeefdeadbeefdeadbeef"]
        with pytest.raises(ValueError, match="expected rc==1, got rc=128"):
            pl.verify_ancestry_and_quarantine(bad_gate, LANE_DIR)
        anc_gate = dict(gate)
        anc_gate["quarantined_commits_forbidden_ancestors"] = [gate["anchor_commit"]]
        with pytest.raises(ValueError, match="is an ancestor of HEAD"):
            pl.verify_ancestry_and_quarantine(anc_gate, LANE_DIR)
    else:
        assert anc["anchor_verified"] is None and anc["quarantine_clear"] is None


def test_probe_k2a_all11_exact_rational_certificates_and_determinism() -> None:
    out = k2a.run_probe_k2a(LANE_DIR, write_output=False)
    assert out["total_case1_marks_audited"] == 11
    assert out["h11_ge_74_marks_total"] == 9
    assert out["h11_ge_74_marks_triangulation_independently_obstructed"] == 9
    assert out["uniform_6_1_feasible_controls_count"] == 2
    assert set(out["uniform_6_1_feasible_control_ids"]) == {
        "KS_59_3_02_CASE1_R7_c6d57df3",
        "KS_59_3_02_CASE1_R27_71d95d44",
    }

    # Check exact rational values for every mark
    expected_spreads = {
        "KS_74_4_04_CASE1_R11_782c8242": Fraction(101, 3),
        "KS_74_4_04_CASE1_R13_7fc44ead": Fraction(101, 3),
        "KS_74_4_05_CASE1_R20_0025d17b": Fraction(450, 59),
        "KS_74_4_05_CASE1_R18_d1fe1527": Fraction(15, 2),
        "KS_74_4_28_CASE1_R69_53b6e8b0": Fraction(107, 39),
        "KS_74_4_29_CASE1_R52_303c02cf": Fraction(73, 29),
        "KS_74_4_29_CASE1_R52_679d5094": Fraction(249, 55),
        "KS_75_3_08_CASE1_R11_7ca1d8c1": Fraction(107, 8),
        "KS_75_3_08_CASE1_R13_28674cd5": Fraction(107, 8),
        "KS_59_3_02_CASE1_R7_c6d57df3": Fraction(1, 1),
        "KS_59_3_02_CASE1_R27_71d95d44": Fraction(1, 1),
    }
    for rec in out["records"]:
        mid = rec["mark_id"]
        exp = expected_spreads[mid]
        assert Fraction(rec["exact_min_kklt_spread"]) == exp, mid
        assert abs(rec["lp_min_kklt_spread_tauS_ge_0"] - float(exp)) < 1e-9, mid
        assert abs(rec["lp_min_kklt_spread_tauS_eq_0"] - float(exp)) < 1e-9, mid
        assert abs(rec["complementary_4x4_det"]) == 6, mid
        if exp > 1:
            dc = rec["exact_dual_certificate"]
            assert dc is not None and dc["admissible_non_bulk_le_0"] is True
            assert Fraction(dc["certified_ratio_exact"]) == exp
        else:
            assert rec["uniform_6_1_all_comp_strictly_positive"] is True
            assert rec["forced_comp_volumes_uniform_6_1_tauS0"] == ["3", "3", "3", "120"]

    # Check stored artifact matches fresh computation (ignoring git-vs-gitless ancestry subdict)
    stored_path = LANE_DIR / "results" / "k2a_lin_equiv_all11.json"
    assert stored_path.is_file()
    stored = pl.strict_json_loads(stored_path.read_text(encoding="utf-8"))
    assert stored["headline_summary"] == out["headline_summary"]
    assert stored["records"] == out["records"]
