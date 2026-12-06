"""Frozen Task-0 fail-closed verdict engine for Wave 26 Track W26-3A3.

Strict compliance:
- Emitted track verdict is derived dynamically from validated per-gate grades
  and unified same-CY3 structural invariants (never hard-coded).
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
    """Compute the W26-3A3 track verdict fail-closed from grades and invariants."""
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

    joint_ads_sm = invariants.get("joint_g1_g2ads_g3_survivors")
    joint_all_g4 = invariants.get("joint_g1_g2ds_g3_g4_survivors")
    if not _is_native_int(joint_ads_sm) or joint_ads_sm < 0:
        errors.append("joint_g1_g2ads_g3_survivors must be a non-negative native int")
    if not _is_native_int(joint_all_g4) or joint_all_g4 < 0:
        errors.append("joint_g1_g2ds_g3_g4_survivors must be a non-negative native int")
    if (
        _is_native_int(joint_ads_sm)
        and _is_native_int(joint_all_g4)
        and joint_all_g4 > joint_ads_sm
    ):
        errors.append(
            "joint_g1_g2ds_g3_g4_survivors cannot exceed joint_g1_g2ads_g3_survivors"
        )

    g1 = grades["G1_geometry_tadpole_headroom"]
    g2 = grades["G2_cmp_safe_so8_lvs_ds_hessian"]
    g3 = grades["G3_u1_clean_3gen_sm_same_cy3"]
    g4 = grades["G4_dark_radiation_dneff_audit"]
    g5 = grades["G5_link4_day0_scoring"]
    v1 = grades["V1_independent_crosscheck_and_lean"]
    v2 = grades["V2_reproducibility_figures_and_hygiene"]

    if (
        errors
        or g1 == "PARTIAL_OR_OPEN"
        or g2 == "OPEN"
        or g3 == "OPEN"
        or g4 == "OPEN"
        or g5 == "OPEN"
        or v1 != "PASS"
        or v2 != "PASS"
    ):
        verdict = "INCOMPLETE_OR_FAILED_VERIFICATION"
        reason = (
            "Gate incomplete, independent cross-check/Lean/hygiene failed, or "
            "frozen compute-policy/proxy-spectrum invariant violated."
        )
    elif (
        g1 == "PASS_TADPOLE_AND_GEOMETRY_HEADROOM"
        and g2 == "PASS_CMP_SAFE_DS_FULL_HESSIAN"
        and g3 == "PASS_U1_CLEAN_3GEN_SM_SAME_CY3"
        and g4 == "PASS_DNEFF_BELOW_0P17_DERIVED"
        and g5 == "SURVIVES_DAY0_DERIVED"
        and joint_all_g4 >= 1
    ):
        verdict = "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0"
        reason = (
            "At least one unified medium-h11 in [7,25], chi < 0 CY3 + smooth orientifold "
            "involution clears all five gates simultaneously: L_cov >= 168 tadpole headroom, "
            "CMP-safe SO(8) LVS dS minimum with strictly positive full real Hessian, "
            "U(1)-clean 3-gen chiral SM, derived Delta N_eff < 0.17, and Day-0 Link 4 survival."
        )
    elif (
        g1 == "PASS_TADPOLE_AND_GEOMETRY_HEADROOM"
        and g2 in ("PASS_CMP_SAFE_DS_FULL_HESSIAN", "PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY")
        and g3 == "PASS_U1_CLEAN_3GEN_SM_SAME_CY3"
        and joint_ads_sm >= 1
        and (g4 == "EXCLUDED_DNEFF_ABOVE_0P17" or g5 == "EXCLUDED_DAY0_DERIVED")
    ):
        verdict = "EXCLUDED_ON_DARK_RADIATION_OR_LINK4"
        reason = (
            "At least one unified medium-h11 in [7,25], chi < 0 CY3 + involution clears "
            "G1 tadpole headroom, CMP-safe LVS stabilization, and G3 U(1)-clean 3-gen SM, "
            "but is decisively excluded by dark radiation (Delta N_eff >= 0.17) or Wave 25 Link 4."
        )
    elif (
        g1 == "PASS_TADPOLE_AND_GEOMETRY_HEADROOM"
        and g2 in ("PASS_CMP_SAFE_DS_FULL_HESSIAN", "PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY")
        and g3 == "PASS_U1_CLEAN_3GEN_SM_SAME_CY3"
        and joint_ads_sm >= 1
    ):
        verdict = "CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN"
        reason = (
            "At least one unified medium-h11 in [7,25], chi < 0 CY3 + involution clears "
            "G1 tadpole headroom, CMP-safe LVS saxion stabilization, and G3 U(1)-clean 3-gen SM "
            "without decisive exclusion, while dS uplift, bulk-axion lifting, dark-radiation "
            "suppression mechanism, or a Day-0 Link 4 corridor remains conditionally open."
        )
    else:
        verdict = "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL"
        reason = (
            "Across the audited medium-h11 in [7,25], chi < 0 Type IIB KS/toric corpus, "
            "no single CY3 + smooth orientifold involution simultaneously clears G1 (L_cov >= 168 "
            "with chi_hat < 0 curve-stretch headroom), G2 (CMP-safe SO(8) LVS + controlled dS/AdS "
            "stabilization), and G3 (U(1)-clean 3-gen chiral SM with massless U(1)_Y and zero exotics)."
        )

    if verdict not in gate["verdict_classes"]:
        raise RuntimeError(f"Emitted verdict {verdict!r} not in frozen verdict_classes")

    return {
        "verdict": verdict,
        "reason": reason,
        "grades": dict(grades),
        "invariants": dict(invariants),
        "errors": errors,
        "link3_full_pass_claimed": bool(verdict == "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0"),
        "link4_day0_pass_claimed": bool(
            verdict == "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0"
            and g5 == "SURVIVES_DAY0_DERIVED"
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
        "joint_g1_g2ads_g3_survivors": 1,
        "joint_g1_g2ds_g3_g4_survivors": 1,
    }
    return {
        "PASS_GOLDILOCKS_MED_H11_ALL_GATES_DAY0": (
            {
                "G1_geometry_tadpole_headroom": "PASS_TADPOLE_AND_GEOMETRY_HEADROOM",
                "G2_cmp_safe_so8_lvs_ds_hessian": "PASS_CMP_SAFE_DS_FULL_HESSIAN",
                "G3_u1_clean_3gen_sm_same_cy3": "PASS_U1_CLEAN_3GEN_SM_SAME_CY3",
                "G4_dark_radiation_dneff_audit": "PASS_DNEFF_BELOW_0P17_DERIVED",
                "G5_link4_day0_scoring": "SURVIVES_DAY0_DERIVED",
                "V1_independent_crosscheck_and_lean": "PASS",
                "V2_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv),
        ),
        "CONDITIONAL_GOLDILOCKS_DS_DR_OR_LINK4_OPEN": (
            {
                "G1_geometry_tadpole_headroom": "PASS_TADPOLE_AND_GEOMETRY_HEADROOM",
                "G2_cmp_safe_so8_lvs_ds_hessian": "PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY",
                "G3_u1_clean_3gen_sm_same_cy3": "PASS_U1_CLEAN_3GEN_SM_SAME_CY3",
                "G4_dark_radiation_dneff_audit": "CONDITIONAL_TUNED_OR_MECHANISM_DEPENDENT",
                "G5_link4_day0_scoring": "UNRESOLVED_OR_OPEN_FAIL_CLOSED",
                "V1_independent_crosscheck_and_lean": "PASS",
                "V2_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv, joint_g1_g2ds_g3_g4_survivors=0),
        ),
        "EXCLUDED_ON_DARK_RADIATION_OR_LINK4": (
            {
                "G1_geometry_tadpole_headroom": "PASS_TADPOLE_AND_GEOMETRY_HEADROOM",
                "G2_cmp_safe_so8_lvs_ds_hessian": "PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY",
                "G3_u1_clean_3gen_sm_same_cy3": "PASS_U1_CLEAN_3GEN_SM_SAME_CY3",
                "G4_dark_radiation_dneff_audit": "EXCLUDED_DNEFF_ABOVE_0P17",
                "G5_link4_day0_scoring": "EXCLUDED_DAY0_DERIVED",
                "V1_independent_crosscheck_and_lean": "PASS",
                "V2_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv, joint_g1_g2ds_g3_g4_survivors=0),
        ),
        "SCOPED_OBSTRUCTION_MED_H11_GOLDILOCKS_WALL": (
            {
                "G1_geometry_tadpole_headroom": "PASS_TADPOLE_AND_GEOMETRY_HEADROOM",
                "G2_cmp_safe_so8_lvs_ds_hessian": "PASS_CMP_SAFE_ADS_OR_AXION_FLAT_ONLY",
                "G3_u1_clean_3gen_sm_same_cy3": "OBSTRUCTED_SM_SAME_CY3_WALL",
                "G4_dark_radiation_dneff_audit": "CONDITIONAL_TUNED_OR_MECHANISM_DEPENDENT",
                "G5_link4_day0_scoring": "UNRESOLVED_OR_OPEN_FAIL_CLOSED",
                "V1_independent_crosscheck_and_lean": "PASS",
                "V2_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv, joint_g1_g2ads_g3_survivors=0, joint_g1_g2ds_g3_g4_survivors=0),
        ),
        "INCOMPLETE_OR_FAILED_VERIFICATION": (
            {
                "G1_geometry_tadpole_headroom": "PASS_TADPOLE_AND_GEOMETRY_HEADROOM",
                "G2_cmp_safe_so8_lvs_ds_hessian": "OPEN",
                "G3_u1_clean_3gen_sm_same_cy3": "PASS_U1_CLEAN_3GEN_SM_SAME_CY3",
                "G4_dark_radiation_dneff_audit": "PASS_DNEFF_BELOW_0P17_DERIVED",
                "G5_link4_day0_scoring": "SURVIVES_DAY0_DERIVED",
                "V1_independent_crosscheck_and_lean": "PASS",
                "V2_reproducibility_figures_and_hygiene": "PASS",
            },
            dict(base_inv),
        ),
    }
