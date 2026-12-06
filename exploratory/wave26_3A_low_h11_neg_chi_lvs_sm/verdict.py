"""Frozen Task-0 fail-closed verdict engine for Wave 26 Track W26-3A.

Strict Erratum 33 compliance:
- Emitted track verdict is derived dynamically from validated per-task grades
  and candidate-level structural invariants (never hard-coded).
- Every verdict class in design_gate.json is reachable on valid concrete inputs.
- Single-grade or invariant mutations live-flip the emitted verdict across every
  decision boundary.
- Rejects fabricated proxy spectra, non-RFC-8259 JSON, or compute-policy breaches.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"


def strict_json_loads(raw: str) -> Any:
    """Parse strict RFC-8259 JSON, rejecting duplicate keys and NaN/Infinity."""

    def _reject_constant(token: str) -> None:
        raise ValueError(f"Non-RFC-8259 numeric constant: {token!r}")

    def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                raise ValueError(f"Duplicate JSON key: {k!r}")
            out[k] = v
        return out

    return json.loads(
        raw,
        parse_constant=_reject_constant,
        object_pairs_hook=_reject_duplicate_keys,
    )


def load_gate(path: Path = GATE_PATH) -> dict[str, Any]:
    return strict_json_loads(path.read_text(encoding="utf-8"))


def _is_native_int(val: Any) -> bool:
    return type(val) is int


def validate_grades(grades: dict[str, str], gate: dict[str, Any] | None = None) -> None:
    gate = gate if gate is not None else load_gate()
    if not isinstance(grades, dict):
        raise ValueError("grades must be a dict")
    spec = gate["tasks"]
    missing = [k for k in spec if k not in grades]
    extra = [k for k in grades if k not in spec]
    if missing or extra:
        raise ValueError(f"Grade keys mismatch: missing={missing}, extra={extra}")
    for task_id, cfg in spec.items():
        val = grades[task_id]
        if not isinstance(val, str) or val not in cfg["allowed_grades"]:
            raise ValueError(
                f"Invalid grade {val!r} for {task_id}; allowed={cfg['allowed_grades']}"
            )


def compute_verdict(
    grades: dict[str, str],
    invariants: dict[str, Any],
    gate: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compute the W26-3A track verdict fail-closed from grades and invariants."""
    gate = gate if gate is not None else load_gate()
    validate_grades(grades, gate)
    if not isinstance(invariants, dict):
        raise ValueError("invariants must be a dict")

    policy = gate["compute_policy"]
    errors: list[str] = []

    if invariants.get("fabricated_proxy_spectrum_used") is not False:
        errors.append("fabricated_proxy_spectrum_used must be False")
    if (
        not _is_native_int(invariants.get("remote_spend_usd"))
        or invariants["remote_spend_usd"] != policy["remote_spend_usd"]
    ):
        errors.append("remote_spend_usd must equal frozen policy (0)")
    if (
        not _is_native_int(invariants.get("tracked_runs_count"))
        or invariants["tracked_runs_count"] != policy["tracked_runs_count"]
    ):
        errors.append("tracked_runs_count must equal frozen policy (0)")
    if (
        not _is_native_int(invariants.get("max_cpu_threads_used"))
        or invariants["max_cpu_threads_used"] < 1
        or invariants["max_cpu_threads_used"] > policy["max_cpu_threads"]
    ):
        errors.append("max_cpu_threads_used exceeds frozen single-thread policy")

    joint_ds_sm = invariants.get("joint_same_cy3_ds_sm_survivors")
    joint_ads_sm = invariants.get("joint_same_cy3_ads_sm_survivors")
    if not _is_native_int(joint_ds_sm) or joint_ds_sm < 0:
        errors.append("joint_same_cy3_ds_sm_survivors must be a non-negative native int")
    if not _is_native_int(joint_ads_sm) or joint_ads_sm < 0:
        errors.append("joint_same_cy3_ads_sm_survivors must be a non-negative native int")
    if _is_native_int(joint_ds_sm) and _is_native_int(joint_ads_sm) and joint_ds_sm > joint_ads_sm:
        errors.append("joint_same_cy3_ds_sm_survivors cannot exceed joint_same_cy3_ads_sm_survivors")

    t1 = grades["T1_toric_orientifold_and_ks_census"]
    t2 = grades["T2_lvs_hessian_control_and_uplift"]
    t3 = grades["T3_chiral_sm_stack_same_cy3"]
    t4 = grades["T4_link4_day0_scoring"]
    t5 = grades["T5_independent_crosscheck_and_lean"]
    t6 = grades["T6_reproducibility_figures_and_hygiene"]

    if (
        errors
        or t1 != "PASS_EXACT_CORPUS"
        or t2 == "OPEN"
        or t3 == "OPEN"
        or t4 == "OPEN"
        or t5 != "PASS"
        or t6 != "PASS"
    ):
        verdict = "INCOMPLETE_OR_FAILED_VERIFICATION"
        reason = (
            "Task incomplete, geometry/Lean/hygiene failed, or frozen policy/proxy invariant violated."
        )
    elif (
        t2 == "PASS_CONTROLLED_DS_FULL_HESSIAN"
        and t3 == "PASS_EXACT_3GEN_SM_SAME_CY3"
        and t4 == "SURVIVES_DAY0_DERIVED"
        and joint_ds_sm >= 1
    ):
        verdict = "PASS_LOW_H11_LVS_SM_DS_DAY0"
        reason = (
            "At least one low-h11 chi<0 CY3 + involution simultaneously clears exact geometry/tadpole, "
            "controlled LVS dS stabilization with strictly positive full Hessian, exact 3-generation "
            "chiral SM with massless hypercharge and zero lethal exotics, and Day-0 Link 4 survival."
        )
    elif (
        t2 in ("PASS_CONTROLLED_DS_FULL_HESSIAN", "PASS_CONTROLLED_ADS_SAXION_ONLY_OR_AXION_FLAT")
        and t3 == "PASS_EXACT_3GEN_SM_SAME_CY3"
        and t4 == "EXCLUDED_DAY0_DERIVED"
        and joint_ads_sm >= 1
    ):
        verdict = "DAY0_EXCLUDED_ON_LINK4"
        reason = (
            "A low-h11 chi<0 CY3 + involution clears same-manifold stabilization and 3-generation SM, "
            "but its derived physical scales are decisively excluded by frozen Wave 25 Link 4 bounds."
        )
    elif (
        t2 in ("PASS_CONTROLLED_DS_FULL_HESSIAN", "PASS_CONTROLLED_ADS_SAXION_ONLY_OR_AXION_FLAT")
        and t3 == "PASS_EXACT_3GEN_SM_SAME_CY3"
        and t4 in ("SURVIVES_DAY0_DERIVED", "UNRESOLVED_OR_OPEN_FAIL_CLOSED")
        and joint_ads_sm >= 1
    ):
        verdict = "CONDITIONAL_ADS_OR_LINK4_OPEN"
        reason = (
            "A low-h11 chi<0 CY3 + involution clears same-manifold controlled AdS stabilization and "
            "3-generation SM without Link 4 exclusion, while dS uplift, bulk axion lifting, or a "
            "Link 4 corridor remains conditionally open."
        )
    else:
        verdict = "SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS"
        reason = (
            "Across the audited h11 in {2,3,4,5,6}, chi < 0 Swiss-cheese and K3-fibered corpus, "
            "no single CY3 + orientifold involution simultaneously clears controlled LVS stabilization "
            "(all curve volumes t^i_str > 1, full positive Hessian, controlled uplift) and an exact "
            "3-generation chiral SM stack with massless hypercharge and zero extra massless U(1)s/exotics."
        )

    if verdict not in gate["verdict_classes"]:
        raise RuntimeError(f"Emitted verdict {verdict!r} not in frozen verdict_classes")

    return {
        "verdict": verdict,
        "reason": reason,
        "grades": dict(grades),
        "invariants": dict(invariants),
        "errors": errors,
        "link3_full_pass_claimed": bool(verdict == "PASS_LOW_H11_LVS_SM_DS_DAY0"),
        "link4_day0_pass_claimed": bool(
            verdict == "PASS_LOW_H11_LVS_SM_DS_DAY0"
            and t4 == "SURVIVES_DAY0_DERIVED"
        ),
        "gate_5_credit": "OPEN",
    }


def synthetic_reachability_witnesses() -> dict[str, tuple[dict[str, str], dict[str, Any]]]:
    """Concrete valid (grades, invariants) witnesses proving every verdict class is reachable."""
    base_inv = {
        "fabricated_proxy_spectrum_used": False,
        "remote_spend_usd": 0,
        "tracked_runs_count": 0,
        "max_cpu_threads_used": 1,
        "joint_same_cy3_ds_sm_survivors": 1,
        "joint_same_cy3_ads_sm_survivors": 1,
    }
    return {
        "PASS_LOW_H11_LVS_SM_DS_DAY0": (
            {
                "T1_toric_orientifold_and_ks_census": "PASS_EXACT_CORPUS",
                "T2_lvs_hessian_control_and_uplift": "PASS_CONTROLLED_DS_FULL_HESSIAN",
                "T3_chiral_sm_stack_same_cy3": "PASS_EXACT_3GEN_SM_SAME_CY3",
                "T4_link4_day0_scoring": "SURVIVES_DAY0_DERIVED",
                "T5_independent_crosscheck_and_lean": "PASS",
                "T6_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv),
        ),
        "CONDITIONAL_ADS_OR_LINK4_OPEN": (
            {
                "T1_toric_orientifold_and_ks_census": "PASS_EXACT_CORPUS",
                "T2_lvs_hessian_control_and_uplift": "PASS_CONTROLLED_ADS_SAXION_ONLY_OR_AXION_FLAT",
                "T3_chiral_sm_stack_same_cy3": "PASS_EXACT_3GEN_SM_SAME_CY3",
                "T4_link4_day0_scoring": "UNRESOLVED_OR_OPEN_FAIL_CLOSED",
                "T5_independent_crosscheck_and_lean": "PASS",
                "T6_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv, joint_same_cy3_ds_sm_survivors=0, joint_same_cy3_ads_sm_survivors=1),
        ),
        "DAY0_EXCLUDED_ON_LINK4": (
            {
                "T1_toric_orientifold_and_ks_census": "PASS_EXACT_CORPUS",
                "T2_lvs_hessian_control_and_uplift": "PASS_CONTROLLED_ADS_SAXION_ONLY_OR_AXION_FLAT",
                "T3_chiral_sm_stack_same_cy3": "PASS_EXACT_3GEN_SM_SAME_CY3",
                "T4_link4_day0_scoring": "EXCLUDED_DAY0_DERIVED",
                "T5_independent_crosscheck_and_lean": "PASS",
                "T6_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv, joint_same_cy3_ds_sm_survivors=0, joint_same_cy3_ads_sm_survivors=1),
        ),
        "SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS": (
            {
                "T1_toric_orientifold_and_ks_census": "PASS_EXACT_CORPUS",
                "T2_lvs_hessian_control_and_uplift": "OBSTRUCTED_CONTROL_OR_UPLIFT",
                "T3_chiral_sm_stack_same_cy3": "OBSTRUCTED_SM_VS_STABILIZATION_CONFLICT",
                "T4_link4_day0_scoring": "UNRESOLVED_OR_OPEN_FAIL_CLOSED",
                "T5_independent_crosscheck_and_lean": "PASS",
                "T6_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv, joint_same_cy3_ds_sm_survivors=0, joint_same_cy3_ads_sm_survivors=0),
        ),
        "INCOMPLETE_OR_FAILED_VERIFICATION": (
            {
                "T1_toric_orientifold_and_ks_census": "PASS_EXACT_CORPUS",
                "T2_lvs_hessian_control_and_uplift": "OPEN",
                "T3_chiral_sm_stack_same_cy3": "PASS_EXACT_3GEN_SM_SAME_CY3",
                "T4_link4_day0_scoring": "SURVIVES_DAY0_DERIVED",
                "T5_independent_crosscheck_and_lean": "PASS",
                "T6_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv),
        ),
    }
