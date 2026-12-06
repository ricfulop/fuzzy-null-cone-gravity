"""Verification suite for B8c-AMD-01: reachability (#3432), tiering (#3399), & basis-direction (#3453)."""
from __future__ import annotations

import hashlib
import subprocess
from fractions import Fraction
from pathlib import Path
from typing import Any

import pytest

from task_c1_flux_binding import CASE_I_WITNESS_INDICES, FLUX_TRANSPORT_REL, FLUX_TRANSPORT_SHA256, LANE_DIR, SCRATCH_ROOT
from verdict import REQUIRED_GATES, REQUIRED_TASKS, VALID_VERDICTS, loads_strict_json
from verdict_guarded import CHAMBER_SCOPE_STATUSES, reduce_b8c_verdict_guarded

REPO_ROOT = LANE_DIR.parents[1]


def _all_done() -> dict[str, str]:
    return {t: "COMPLETED" for t in REQUIRED_TASKS}


def _base_gates(**overrides: Any) -> dict[str, Any]:
    g: dict[str, Any] = {k: True for k in REQUIRED_GATES}
    g["kklt_stabilized_chamber_passed_controls"] = False
    g.update(overrides)
    return g


def test_amendment_01_pins_and_frozen_base_immutability() -> None:
    amd = loads_strict_json((LANE_DIR / "amendment_01.json").read_text(encoding="utf-8"))
    assert amd["schema"] == "wave25_B8c_amendment_v1"
    assert amd["additive_only_no_base_mutation"] is True

    gate_sha = hashlib.sha256((LANE_DIR / "design_gate.json").read_bytes()).hexdigest()
    verdict_sha = hashlib.sha256((LANE_DIR / "verdict.py").read_bytes()).hexdigest()
    assert gate_sha == amd["amends_frozen_gate_sha256"]
    assert verdict_sha == amd["amends_frozen_verdict_sha256"]

    has_git = (REPO_ROOT / ".git").exists()
    for name, pin in amd["pinned_companion_artifacts"].items():
        scr = SCRATCH_ROOT / pin["scratch_relpath"]
        if scr.exists():
            assert hashlib.sha256(scr.read_bytes()).hexdigest() == pin["sha256"], f"Scratch mismatch: {name}"
        if has_git and pin["commit_ref"] != "external_scratch_artifact":
            proc = subprocess.run(
                ["git", "show", f"{pin['commit_ref']}:{pin['repo_relpath']}"],
                cwd=str(REPO_ROOT),
                capture_output=True,
                check=True,
            )
            assert hashlib.sha256(proc.stdout).hexdigest() == pin["sha256"], f"Git mismatch: {name}"


def test_all_four_verdict_classes_reachable_and_fail_closed_basalt_3432() -> None:
    reached: set[str] = set()

    v_blk = reduce_b8c_verdict_guarded(
        _all_done(),
        _base_gates(ks74_04_m_lattice_101_3_obstruction_certified=False),
        chamber_scope_status="CONDITIONAL",
    )
    reached.add(v_blk["verdict"])
    assert v_blk["verdict"] == "BLOCKED"
    assert v_blk["alpha_prime_gv_control_certified"] is False

    v_obs = reduce_b8c_verdict_guarded(
        _all_done(),
        _base_gates(),
        chamber_scope_status="OBSTRUCTED",
        stabilized_chamber_available=False,
    )
    reached.add(v_obs["verdict"])
    assert v_obs["verdict"] == "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
    assert v_obs["alpha_prime_gv_control_certified"] is False

    v_obs2 = reduce_b8c_verdict_guarded(
        _all_done(),
        _base_gates(),
        chamber_scope_status="OBSTRUCTED",
        stabilized_chamber_available=True,
    )
    assert v_obs2["verdict"] == "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
    assert "failed alpha'/BBHL/GV controls" in v_obs2["reason"]

    v_cond = reduce_b8c_verdict_guarded(
        _all_done(),
        _base_gates(),
        chamber_scope_status="CONDITIONAL",
        stabilized_chamber_available=False,
    )
    reached.add(v_cond["verdict"])
    assert v_cond["verdict"] == "FLUX_BOUND_AND_CONTROLS_CONDITIONAL"
    assert v_cond["alpha_prime_gv_control_certified"] is False

    v_cert = reduce_b8c_verdict_guarded(
        _all_done(),
        _base_gates(kklt_stabilized_chamber_passed_controls=True),
        chamber_scope_status="CERTIFIED",
        stabilized_chamber_available=True,
    )
    reached.add(v_cert["verdict"])
    assert v_cert["verdict"] == "FULL_B8C_FLUX_AND_ALPHA_PRIME_CERTIFIED"
    assert v_cert["alpha_prime_gv_control_certified"] is True

    assert reached == set(VALID_VERDICTS)

    # Contradictory & invalid inputs must fail closed
    with pytest.raises(ValueError):
        reduce_b8c_verdict_guarded(_all_done(), _base_gates(), chamber_scope_status="UNKNOWN")
    with pytest.raises(ValueError):
        reduce_b8c_verdict_guarded(
            _all_done(), _base_gates(), chamber_scope_status="CERTIFIED", stabilized_chamber_available=True
        )
    with pytest.raises(ValueError):
        reduce_b8c_verdict_guarded(
            _all_done(),
            _base_gates(kklt_stabilized_chamber_passed_controls=True),
            chamber_scope_status="CONDITIONAL",
            stabilized_chamber_available=False,
        )
    with pytest.raises(ValueError):
        reduce_b8c_verdict_guarded(
            _all_done(),
            _base_gates(),
            chamber_scope_status="CONDITIONAL",
            stabilized_chamber_available=True,
        )
    assert tuple(CHAMBER_SCOPE_STATUSES) == ("OBSTRUCTED", "CONDITIONAL", "CERTIFIED")


def test_156_native_mori_pairings_and_krypton_3453_basis_regression() -> None:
    raw = (SCRATCH_ROOT / FLUX_TRANSPORT_REL).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == FLUX_TRANSPORT_SHA256
    ft = loads_strict_json(raw.decode("utf-8"))

    P = [[Fraction(x) for x in row] for row in ft["basis_map"]["P"]]
    mori_rays = [[Fraction(x) for x in r] for r in ft["native_mori_rays"]]
    assert len(mori_rays) == 12
    sole_neg = [Fraction(x) for x in ft["native_sole_negative_mori_ray"]]
    assert sole_neg == [Fraction(0), Fraction(0), Fraction(1), Fraction(0)]
    # P * sole_neg = (0, 0, -1, 2)^T
    p_times_sole = [sum(P[i][j] * sole_neg[j] for j in range(4)) for i in range(4)]
    assert p_times_sole == [Fraction(0), Fraction(0), Fraction(-1), Fraction(2)]

    by_idx = {int(w["witness_index"]): w for w in ft["witnesses"]}
    assert tuple(sorted(by_idx)) == CASE_I_WITNESS_INDICES

    total_pairings = 0
    for idx in CASE_I_WITNESS_INDICES:
        w = by_idx[idx]
        p_nat = [Fraction(x) for x in w["native"]["p"]]
        p_src = [Fraction(x) for x in w["source"]["p"]]
        stored = [Fraction(x) for x in w["native"]["mori_pairings"]]
        # Correct pairing: native Mori rays paired against p_native = P^T p_source
        computed_nat = [sum(r[j] * p_nat[j] for j in range(4)) for r in mori_rays]
        assert computed_nat == stored
        assert w["inside_frozen_native_flux_box"] is False
        assert sum(sole_neg[j] * p_nat[j] for j in range(4)) < 0
        # Live basis-direction mutation (#3453): omitting P^T and pairing native Mori rays directly with p_source
        # yields false >= +1/8 feasibility on ALL 13 witnesses!
        wrong_direct = [sum(r[j] * p_src[j] for j in range(4)) for r in mori_rays]
        assert min(wrong_direct) >= Fraction(1, 8)
        total_pairings += len(computed_nat)

    assert total_pairings == 156
    expected_w8_9_12_13_17 = [Fraction(-1, 2), Fraction(-1, 2), Fraction(-1, 1), Fraction(-1, 1), Fraction(-1, 8)]
    got_margins = [sum(sole_neg[j] * Fraction(x) for j, x in enumerate(by_idx[i]["native"]["p"])) for i in (8, 9, 12, 13, 17)]
    assert got_margins == expected_w8_9_12_13_17
