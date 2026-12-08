"""Frozen Task-0 Unit Tests for Wave 28 Track W28-A Design Gate & Verdict Reducer.

This file is frozen at Task 0 and MUST remain byte-identical through final verification.
"""

from __future__ import annotations

from pathlib import Path
import pytest

import verdict as V

HERE = Path(__file__).resolve().parent


def _base_open_grades() -> dict[str, str]:
    return {t: "OPEN" for t in V.REQUIRED_TASKS}


def test_gate_schema_and_hygiene() -> None:
    gate = V.load_gate(HERE / "design_gate.json")
    assert gate["schema_version"] == "wave28-A-design-gate/1"
    assert gate["track_code"] == "W28-A"
    assert gate["baseline_commit"] == "86058231da7fe02bdb454ce7ff76a36a8bbbe6a9"
    assert gate["compute_policy"]["local_cpu_only"] is True
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["tracked_runs_count"] == 0
    assert gate["frozen_physics_thresholds"]["forbid_fabricated_proxy_spectrum"] is True
    assert set(gate["tasks"].keys()) == set(V.REQUIRED_TASKS)
    assert gate["verdict_classes"] == [
        V.VERDICT_SURVIVOR,
        V.VERDICT_SCOPED_OBSTRUCTION,
        V.VERDICT_HOLD_OPEN_GAP,
    ]
    # Banned 3-letter token self-check across Task-0 frozen files
    banned = "".join(["o", "r", "x"])
    home_tok = "/" + "users" + "/"
    for fname in ("design_gate.json", "verdict.py", "test_gate.py"):
        txt = (HERE / fname).read_text(encoding="utf-8").lower()
        assert banned not in txt, f"Banned token found in {fname}"
        assert home_tok not in txt, f"Hardcoded user home path found in {fname}"


def test_strict_json_rejects_nan_inf_and_duplicates() -> None:
    with pytest.raises(ValueError):
        V.strict_json_loads('{"a": 1, "a": 2}')
    with pytest.raises(ValueError):
        V.strict_json_loads('{"x": NaN}')
    with pytest.raises(ValueError):
        V.strict_json_loads('{"x": Infinity}')
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": float("nan")})
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": float("inf")})


def test_verdict_fail_closed_on_open_or_proxy_or_failed_verification() -> None:
    res_open = V.compute_verdict(
        _base_open_grades(),
        unified_compact_g2_survivors=0,
        link1_admissible_unified_survivors=0,
        link4_day0_survives_unified_count=0,
        eft_dynamical_walls_hit=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert res_open["verdict"] == V.VERDICT_HOLD_OPEN_GAP
    assert res_open["link3_full_pass_claimed"] is False
    assert res_open["link4_day0_pass_claimed"] is False
    assert res_open["gate_5_credit"] == "OPEN"

    # Fabricated proxy must force HOLD_EXACT_OPEN_GAP even if all grades pass
    survivor_grades = {
        "P1_g2_geometry_chiral_sm": "PASS_EXPLICIT_COMPACT_G2_CHIRAL_SM_AND_RACETRACK",
        "P2_120digit_g2_ds_moduli_stab": "PASS_CONTROLLED_COMPACT_METRIC_DS_STABILIZATION",
        "P3_g2_axiverse_hydra_and_day0_bounds": "PASS_ALL_DAY0_COSMO_AND_PARTICLE_BOUNDS",
        "P4_link1_w26_1_eft_gate_and_link4_audit": "SURVIVES_LINK1_AND_LINK4_UNIFIED",
        "V1_independent_crosscheck_and_lean": "PASS",
        "V2_reproducibility_figures_and_hygiene": "PASS",
    }
    res_fab = V.compute_verdict(
        survivor_grades,
        unified_compact_g2_survivors=1,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=1,
        eft_dynamical_walls_hit=0,
        fabricated_proxy_spectrum_used=True,
    )
    assert res_fab["verdict"] == V.VERDICT_HOLD_OPEN_GAP
    assert res_fab["link4_day0_pass_claimed"] is False

    # Failed V1 forces HOLD_EXACT_OPEN_GAP
    bad_v1 = dict(survivor_grades, V1_independent_crosscheck_and_lean="FAIL")
    res_v1 = V.compute_verdict(
        bad_v1,
        unified_compact_g2_survivors=1,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=1,
        eft_dynamical_walls_hit=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert res_v1["verdict"] == V.VERDICT_HOLD_OPEN_GAP


def test_verdict_three_way_branches() -> None:
    # Branch 1: SURVIVOR_G2_MTHEORY_TOE_CANDIDATE
    surv = V.compute_verdict(
        {
            "P1_g2_geometry_chiral_sm": "PASS_EXPLICIT_COMPACT_G2_CHIRAL_SM_AND_RACETRACK",
            "P2_120digit_g2_ds_moduli_stab": "PASS_CONTROLLED_COMPACT_METRIC_DS_STABILIZATION",
            "P3_g2_axiverse_hydra_and_day0_bounds": "PASS_ALL_DAY0_COSMO_AND_PARTICLE_BOUNDS",
            "P4_link1_w26_1_eft_gate_and_link4_audit": "SURVIVES_LINK1_AND_LINK4_UNIFIED",
            "V1_independent_crosscheck_and_lean": "PASS",
            "V2_reproducibility_figures_and_hygiene": "PASS",
        },
        unified_compact_g2_survivors=1,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=1,
        eft_dynamical_walls_hit=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert surv["verdict"] == V.VERDICT_SURVIVOR
    assert surv["link3_full_pass_claimed"] is True
    assert surv["link4_day0_pass_claimed"] is True
    assert surv["gate_5_credit"] == "EARNED_DAY0_DERIVED"

    # Branch 2: SCOPED_OBSTRUCTION_G2_MTHEORY
    obs = V.compute_verdict(
        {
            "P1_g2_geometry_chiral_sm": "OBSTRUCTED_COMPACT_G2_FAMILIES_NO_CHIRAL_SM_OR_RACETRACK",
            "P2_120digit_g2_ds_moduli_stab": "OBSTRUCTED_MODULI_STAB_CONTROL_OR_TACHYON",
            "P3_g2_axiverse_hydra_and_day0_bounds": "OBSTRUCTED_G2_HYDRA_WINO_BHSR_OR_PROTON_DECAY",
            "P4_link1_w26_1_eft_gate_and_link4_audit": "EFT_BENCHMARK_LINK1_ADMISSIBLE_ZERO_UNIFIED_LINK4_OPEN",
            "V1_independent_crosscheck_and_lean": "PASS",
            "V2_reproducibility_figures_and_hygiene": "PASS",
        },
        unified_compact_g2_survivors=0,
        link1_admissible_unified_survivors=0,
        link4_day0_survives_unified_count=0,
        eft_dynamical_walls_hit=3,
        fabricated_proxy_spectrum_used=False,
    )
    assert obs["verdict"] == V.VERDICT_SCOPED_OBSTRUCTION
    assert obs["link3_full_pass_claimed"] is False
    assert obs["link4_day0_pass_claimed"] is False
    assert obs["gate_5_credit"] == "OPEN"

    # Branch 3: HOLD_EXACT_OPEN_GAP when EFT clears all walls and only compact global G2 metric/singularity is open
    hold = V.compute_verdict(
        {
            "P1_g2_geometry_chiral_sm": "OPEN_GLOBAL_EXISTENCE_ONLY_LOCAL_CONSISTENT",
            "P2_120digit_g2_ds_moduli_stab": "PARTIAL_ANSATZ_EFT_DS_NO_COMPACT_METRIC_OR_FLAT_AXIONS",
            "P3_g2_axiverse_hydra_and_day0_bounds": "PASS_ALL_DAY0_COSMO_AND_PARTICLE_BOUNDS",
            "P4_link1_w26_1_eft_gate_and_link4_audit": "EFT_BENCHMARK_LINK1_ADMISSIBLE_ZERO_UNIFIED_LINK4_OPEN",
            "V1_independent_crosscheck_and_lean": "PASS",
            "V2_reproducibility_figures_and_hygiene": "PASS",
        },
        unified_compact_g2_survivors=0,
        link1_admissible_unified_survivors=0,
        link4_day0_survives_unified_count=0,
        eft_dynamical_walls_hit=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert hold["verdict"] == V.VERDICT_HOLD_OPEN_GAP
    assert hold["link3_full_pass_claimed"] is False
    assert hold["link4_day0_pass_claimed"] is False


def test_verdict_rejects_inconsistent_counts() -> None:
    with pytest.raises(ValueError):
        V.compute_verdict(
            {
                "P1_g2_geometry_chiral_sm": "OBSTRUCTED_COMPACT_G2_FAMILIES_NO_CHIRAL_SM_OR_RACETRACK",
                "P2_120digit_g2_ds_moduli_stab": "OBSTRUCTED_MODULI_STAB_CONTROL_OR_TACHYON",
                "P3_g2_axiverse_hydra_and_day0_bounds": "OBSTRUCTED_G2_HYDRA_WINO_BHSR_OR_PROTON_DECAY",
                "P4_link1_w26_1_eft_gate_and_link4_audit": "SURVIVES_LINK1_AND_LINK4_UNIFIED",
                "V1_independent_crosscheck_and_lean": "PASS",
                "V2_reproducibility_figures_and_hygiene": "PASS",
            },
            unified_compact_g2_survivors=0,
            link1_admissible_unified_survivors=0,
            link4_day0_survives_unified_count=0,
            eft_dynamical_walls_hit=2,
            fabricated_proxy_spectrum_used=False,
        )
    with pytest.raises(ValueError):
        V.compute_verdict(
            {
                "P1_g2_geometry_chiral_sm": "PASS_EXPLICIT_COMPACT_G2_CHIRAL_SM_AND_RACETRACK",
                "P2_120digit_g2_ds_moduli_stab": "PASS_CONTROLLED_COMPACT_METRIC_DS_STABILIZATION",
                "P3_g2_axiverse_hydra_and_day0_bounds": "PASS_ALL_DAY0_COSMO_AND_PARTICLE_BOUNDS",
                "P4_link1_w26_1_eft_gate_and_link4_audit": "SURVIVES_LINK1_AND_LINK4_UNIFIED",
                "V1_independent_crosscheck_and_lean": "PASS",
                "V2_reproducibility_figures_and_hygiene": "PASS",
            },
            unified_compact_g2_survivors=1,
            link1_admissible_unified_survivors=2,
            link4_day0_survives_unified_count=1,
            eft_dynamical_walls_hit=0,
            fabricated_proxy_spectrum_used=False,
        )
