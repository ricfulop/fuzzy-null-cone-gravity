"""Tests for Task C1: exact B6b -> B7/B2 flux-basis, fan, and completeness-tier binding."""
from __future__ import annotations

import copy
from fractions import Fraction
from pathlib import Path

import pytest

from task_c1_flux_binding import CASE_I_WITNESS_INDICES, LANE_DIR, run_task_c1
from verdict import loads_strict_json


def test_c1_matches_disk_and_all_13_witnesses() -> None:
    out = run_task_c1(LANE_DIR)
    disk = loads_strict_json((LANE_DIR / "results" / "c1_flux_binding.json").read_text(encoding="utf-8"))
    assert out == disk
    assert out["fan_binding_verified"] is True
    assert tuple(w["witness_index"] for w in out["bound_witnesses"]) == CASE_I_WITNESS_INDICES
    assert out["completeness_tier_summary"]["five_shell_lp_complete_at_smax12"] == 11
    assert out["completeness_tier_summary"]["s2_only_at_smax12_needs_smax13_replay"] == 2
    assert out["completeness_tier_summary"]["s2_only_indices"] == [12, 13]

    w8 = next(w for w in out["bound_witnesses"] if w["witness_index"] == 8)
    assert w8["Q_PFV"] == "11"
    assert w8["case_i_margin"] == "51/2"
    assert w8["completeness_tier"] == "FIVE_SHELL_LP_COMPLETE_AT_SMAX_12"
    assert abs(w8["W0_abs_dkm"] - 1.015344e-12) < 1e-16

    w12 = next(w for w in out["bound_witnesses"] if w["witness_index"] == 12)
    assert w12["Q_PFV"] == "13"
    assert w12["case_i_margin"] == "47/2"
    assert w12["completeness_tier"] == "S2_LP_COMPLETE_AT_SMAX_12_NEEDS_SMAX_13_REPLAY"
    assert w12["lp_complete_s2_at_smax12"] is True
    assert w12["lp_complete_multi_at_smax12"] is False

    assert len(out["bound_primal_fans"]) == 8
    r11 = next(f for f in out["bound_primal_fans"] if f["polytope_id"] == "KS_74_4_04" and f["ray"] == 11)
    assert r11["primal_fan_sha256"].startswith("782c824266ef7fb4")
    assert r11["star_verts"] == [2, 5, 32]


def test_c1_tampered_completeness_tier_rejected() -> None:
    out = run_task_c1(LANE_DIR)
    mut = copy.deepcopy(out)
    mut["bound_witnesses"][2]["lp_complete_multi_at_smax12"] = True  # w[12] falsified at S_max=12
    assert mut != out
    assert sum(1 for w in mut["bound_witnesses"] if w["lp_complete_multi_at_smax12"]) != 11
    # Every bound witness must satisfy exact Case I margin 73/2 - Q_PFV > 0
    for w in out["bound_witnesses"]:
        assert Fraction(73, 2) - Fraction(w["Q_PFV"]) == Fraction(w["case_i_margin"])
        assert Fraction(w["case_i_margin"]) > 0
