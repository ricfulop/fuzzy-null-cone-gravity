"""Frozen Task-0 Gate & Verdict Reachability / Live Grade-Flip Tests for Wave 27 Track W27-3A."""

from __future__ import annotations

import pytest

import verdict as V


def _obstruction_grades() -> dict[str, str]:
    return {
        "E1_nontoric_quotient_lvs_escape": "PARTIAL_ESCAPE1_LVS_DR_PASS_SM_OR_RIGIDITY_BLOCKED",
        "E2_small_h11_nonequal_pfaffian_kklt_escape": "PARTIAL_ESCAPE2_EFT_KKLT_DS_PASS_MICROSCOPIC_OR_SM_BLOCKED",
        "E3_link1_uv_eft_and_link4_ematrix_scoring": "LINK1_ADMISSIBLE_LINK4_EXCLUDED_OR_UNRESOLVED_FAIL_CLOSED",
        "V1_independent_crosscheck_and_lean": "PASS",
        "V2_reproducibility_figures_and_hygiene": "PASS",
    }


def test_design_gate_schema_and_policy() -> None:
    gate = V.load_gate()
    assert gate["schema_version"] == "wave27-3A-design-gate/1"
    assert gate["track_code"] == "W27-3A"
    assert gate["compute_policy"]["local_cpu_only"] is True
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["tracked_runs_count"] == 0
    assert tuple(gate["tasks"].keys()) == V.REQUIRED_TASKS
    assert len(gate["verdict_classes"]) == 5


def test_strict_rfc8259_json_rejects_nan_inf_and_dups() -> None:
    for bad in ('{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}', '{"a": 1, "a": 2}'):
        with pytest.raises(ValueError):
            V.strict_json_loads(bad)
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": float("nan")})
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": float("inf")})


def test_all_five_verdict_classes_reachable_and_live_grade_flips() -> None:
    gate = V.load_gate()
    reached: set[str] = set()

    # 1. PASS_CONSTRUCTIVE_IIB_ESCAPE_UNIFIED_SURVIVOR (via Escape 1)
    g1 = {
        "E1_nontoric_quotient_lvs_escape": "PASS_ESCAPE1_UNIFIED_SURVIVOR",
        "E2_small_h11_nonequal_pfaffian_kklt_escape": "OBSTRUCTED_ESCAPE2_KKLT_CONTROL_OR_SM",
        "E3_link1_uv_eft_and_link4_ematrix_scoring": "SURVIVES_LINK1_AND_LINK4_DAY0_UNIFIED",
        "V1_independent_crosscheck_and_lean": "PASS",
        "V2_reproducibility_figures_and_hygiene": "PASS",
    }
    res1 = V.compute_verdict(
        g1,
        escape1_unified_survivors=1,
        escape2_unified_survivors=0,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=1,
        link4_day0_excluded_unified_count=0,
        fabricated_proxy_spectrum_used=False,
        gate=gate,
    )
    assert res1["verdict"] == V.VERDICT_PASS_UNIFIED
    assert res1["link3_full_pass_claimed"] is True
    assert res1["link4_day0_pass_claimed"] is True
    assert res1["gate_5_credit"] == "EARNED_DAY0_DERIVED"
    reached.add(res1["verdict"])

    # Also reachable via Escape 2!
    g1_e2 = {
        "E1_nontoric_quotient_lvs_escape": "OBSTRUCTED_ESCAPE1_GEOMETRY_TADPOLE_OR_SM",
        "E2_small_h11_nonequal_pfaffian_kklt_escape": "PASS_ESCAPE2_UNIFIED_SURVIVOR",
        "E3_link1_uv_eft_and_link4_ematrix_scoring": "SURVIVES_LINK1_AND_LINK4_DAY0_UNIFIED",
        "V1_independent_crosscheck_and_lean": "PASS",
        "V2_reproducibility_figures_and_hygiene": "PASS",
    }
    res1_e2 = V.compute_verdict(
        g1_e2,
        escape1_unified_survivors=0,
        escape2_unified_survivors=1,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=1,
        link4_day0_excluded_unified_count=0,
        fabricated_proxy_spectrum_used=False,
        gate=gate,
    )
    assert res1_e2["verdict"] == V.VERDICT_PASS_UNIFIED

    # 2. CONDITIONAL_CONSTRUCTIVE_ESCAPE_LINK1_PASS_LINK4_OPEN
    g2 = dict(g1)
    g2["E3_link1_uv_eft_and_link4_ematrix_scoring"] = "LINK1_ADMISSIBLE_LINK4_EXCLUDED_OR_UNRESOLVED_FAIL_CLOSED"
    res2 = V.compute_verdict(
        g2,
        escape1_unified_survivors=1,
        escape2_unified_survivors=0,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=0,
        link4_day0_excluded_unified_count=0,
        fabricated_proxy_spectrum_used=False,
        gate=gate,
    )
    assert res2["verdict"] == V.VERDICT_CONDITIONAL_LINK4_OPEN
    assert res2["link3_full_pass_claimed"] is True
    assert res2["link4_day0_pass_claimed"] is False
    assert res2["gate_5_credit"] == "OPEN"
    reached.add(res2["verdict"])

    # 3. EXCLUDED_ON_LINK1_OR_LINK4 (via Link 1 coupled SDP rejection AND via Link 4 Day-0 exclusion)
    g3_l1 = dict(g1)
    g3_l1["E3_link1_uv_eft_and_link4_ematrix_scoring"] = "REJECTED_BY_LINK1_COUPLED_SDP_OR_SINGLE_CHANNEL"
    res3_l1 = V.compute_verdict(
        g3_l1,
        escape1_unified_survivors=1,
        escape2_unified_survivors=0,
        link1_admissible_unified_survivors=0,
        link4_day0_survives_unified_count=0,
        link4_day0_excluded_unified_count=0,
        fabricated_proxy_spectrum_used=False,
        gate=gate,
    )
    assert res3_l1["verdict"] == V.VERDICT_EXCLUDED_LINK1_OR_LINK4
    assert res3_l1["link3_full_pass_claimed"] is False
    reached.add(res3_l1["verdict"])

    res3_l4 = V.compute_verdict(
        g2,
        escape1_unified_survivors=1,
        escape2_unified_survivors=0,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=0,
        link4_day0_excluded_unified_count=1,
        fabricated_proxy_spectrum_used=False,
        gate=gate,
    )
    assert res3_l4["verdict"] == V.VERDICT_EXCLUDED_LINK1_OR_LINK4
    assert res3_l4["link4_day0_pass_claimed"] is False

    # 4. SCOPED_OBSTRUCTION_BOTH_ESCAPES_CLOSED
    res4 = V.compute_verdict(
        _obstruction_grades(),
        escape1_unified_survivors=0,
        escape2_unified_survivors=0,
        link1_admissible_unified_survivors=0,
        link4_day0_survives_unified_count=0,
        link4_day0_excluded_unified_count=0,
        fabricated_proxy_spectrum_used=False,
        gate=gate,
    )
    assert res4["verdict"] == V.VERDICT_SCOPED_OBSTRUCTION
    assert res4["link3_full_pass_claimed"] is False
    assert res4["link4_day0_pass_claimed"] is False
    assert res4["gate_5_credit"] == "OPEN"
    reached.add(res4["verdict"])

    # 5. INCOMPLETE_OR_FAILED_VERIFICATION (live grade flips on V1, V2, OPEN, and fabricated proxy)
    for bad_key, bad_val in [
        ("V1_independent_crosscheck_and_lean", "FAIL"),
        ("V2_reproducibility_figures_and_hygiene", "FAIL"),
        ("E1_nontoric_quotient_lvs_escape", "OPEN"),
        ("E2_small_h11_nonequal_pfaffian_kklt_escape", "OPEN"),
        ("E3_link1_uv_eft_and_link4_ematrix_scoring", "OPEN"),
    ]:
        gb = _obstruction_grades()
        gb[bad_key] = bad_val
        rb = V.compute_verdict(
            gb,
            escape1_unified_survivors=0,
            escape2_unified_survivors=0,
            link1_admissible_unified_survivors=0,
            link4_day0_survives_unified_count=0,
            link4_day0_excluded_unified_count=0,
            fabricated_proxy_spectrum_used=False,
            gate=gate,
        )
        assert rb["verdict"] == V.VERDICT_INCOMPLETE
        reached.add(rb["verdict"])

    # Fabricated proxy forces INCOMPLETE even when all grades look like PASS
    rfab = V.compute_verdict(
        g1,
        escape1_unified_survivors=1,
        escape2_unified_survivors=0,
        link1_admissible_unified_survivors=1,
        link4_day0_survives_unified_count=1,
        link4_day0_excluded_unified_count=0,
        fabricated_proxy_spectrum_used=True,
        gate=gate,
    )
    assert rfab["verdict"] == V.VERDICT_INCOMPLETE
    assert rfab["gate_5_credit"] == "OPEN"

    assert reached == set(gate["verdict_classes"])


def test_reject_inconsistent_counts_and_invalid_grades() -> None:
    gate = V.load_gate()
    g = _obstruction_grades()
    with pytest.raises(ValueError):
        V.compute_verdict(
            g,
            escape1_unified_survivors=1,  # inconsistent with PARTIAL grade
            escape2_unified_survivors=0,
            link1_admissible_unified_survivors=0,
            link4_day0_survives_unified_count=0,
            link4_day0_excluded_unified_count=0,
            fabricated_proxy_spectrum_used=False,
            gate=gate,
        )
    g_bad = dict(g)
    g_bad["V1_independent_crosscheck_and_lean"] = "BOGUS"
    with pytest.raises(ValueError):
        V.compute_verdict(
            g_bad,
            escape1_unified_survivors=0,
            escape2_unified_survivors=0,
            link1_admissible_unified_survivors=0,
            link4_day0_survives_unified_count=0,
            link4_day0_excluded_unified_count=0,
            fabricated_proxy_spectrum_used=False,
            gate=gate,
        )
    # Reject bool masquerading as int
    with pytest.raises(ValueError):
        V.compute_verdict(
            g,
            escape1_unified_survivors=False,  # type: ignore[arg-type]
            escape2_unified_survivors=0,
            link1_admissible_unified_survivors=0,
            link4_day0_survives_unified_count=0,
            link4_day0_excluded_unified_count=0,
            fabricated_proxy_spectrum_used=False,
            gate=gate,
        )
