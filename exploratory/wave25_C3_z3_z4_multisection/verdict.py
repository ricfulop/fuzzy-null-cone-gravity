"""Small exact charge gate for the Wave 25 C3 preflight."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
HANDOFF_PATH = HERE / "handoff.json"
Z4_ANOMALY_ASSUMPTIONS_PATH = HERE / "z4_anomaly_assumptions.json"

# This evidence manifest pins the conditional Z4 result to the cross-family
# audit report digest. A changed or incomplete manifest cannot pass G0.
SUPPORTED_Z4_ANOMALY_ASSUMPTIONS = {
    "schema_version": 1,
    "group_order": 4,
    "number_of_generations": 3,
    "right_handed_neutrino_count": 3,
    "right_handed_neutrino_charge_mod4": 1,
    "target_charge_assignment_mod4": {
        "10_matter": 1,
        "5bar_matter": 1,
        "5_Hu": 2,
        "5bar_Hd": 2,
    },
    "source": {
        "audit_commit": "f4c9547",
        "target_commit": "caa0a898",
        "finding": "V01-V04",
        "report_path": "artifacts/wave25-X-C3-z3-z4-multisection-audit-2026-12-04/report.md",
        "report_sha256": "038431de6ac2e55751d9b234e04b8b9d441265c4c45503cfd6072204e731a955",
    },
    "scope_limit": "conditional SU(5) charge-level anomaly witness; not a matter-surface assignment, flux vacuum, or stabilized model",
}


def charge_mod(order: int, charges: list[int]) -> int:
    if order <= 1 or any(not isinstance(q, int) or q < 0 for q in charges):
        raise ValueError("order must exceed one and charges must be nonnegative integers")
    return sum(charges) % order


def z3_nontrivial_order_two_residues() -> list[int]:
    return [q for q in range(1, 3) if (2 * q) % 3 == 0]


def z4_charge_ledger(charges: dict[str, int]) -> dict[str, int]:
    q10 = charges["10_matter"]
    q5m = charges["5bar_matter"]
    qhu = charges["5_Hu"]
    qhd = charges["5bar_Hd"]
    return {
        "up_yukawa_10_10_5Hu": charge_mod(4, [q10, q10, qhu]),
        "down_yukawa_10_5bar_5barHd": charge_mod(4, [q10, q5m, qhd]),
        "mu_5Hu_5barHd": charge_mod(4, [qhu, qhd]),
        "dimension4_10_5bar_5bar": charge_mod(4, [q10, q5m, q5m]),
        "dimension4_5bar_5Hu": charge_mod(4, [q5m, qhu]),
        "dimension5_10_10_10_5bar": charge_mod(4, [q10, q10, q10, q5m]),
    }


def z4_anomaly_ledger(charges: dict[str, int], assumptions: dict[str, Any]) -> dict[str, int]:
    """Recompute the audited SU(5)^2 and gravitational Z4 residues."""
    q10 = charges["10_matter"]
    q5m = charges["5bar_matter"]
    qhu = charges["5_Hu"]
    qhd = charges["5bar_Hd"]
    order = assumptions["group_order"]
    generations = assumptions["number_of_generations"]
    matter_gravity = generations * (10 * q10 + 5 * q5m) + 5 * qhu + 5 * qhd
    return {
        "su5_squared_z4": (generations * (3 * q10 + q5m) + qhu + qhd) % order,
        "gravity_squared_z4_no_rhns": matter_gravity % order,
        "gravity_squared_z4_with_declared_rhns": (
            matter_gravity
            + assumptions["right_handed_neutrino_count"]
            * assumptions["right_handed_neutrino_charge_mod4"]
        ) % order,
    }


def z3_charge_ledger(charges: dict[str, int]) -> dict[str, int]:
    q10 = charges["10_matter"]
    q5m = charges["5bar_matter"]
    qhu = charges["5_Hu"]
    qhd = charges["5bar_Hd"]
    return {
        "up_yukawa_10_10_5Hu": charge_mod(3, [q10, q10, qhu]),
        "down_yukawa_10_5bar_5barHd": charge_mod(3, [q10, q5m, qhd]),
        "mu_5Hu_5barHd": charge_mod(3, [qhu, qhd]),
        "dimension4_10_5bar_5bar": charge_mod(3, [q10, q5m, q5m]),
        "dimension4_5bar_5Hu": charge_mod(3, [q5m, qhu]),
        "dimension5_10_10_10_5bar": charge_mod(3, [q10, q10, q10, q5m]),
    }


def z3_anomaly_ledger(charges: dict[str, int], right_handed_neutrino_charge: int) -> dict[str, int]:
    """Recompute the audited SU(5)^2 and gravitational Z3 residues for three families."""
    q10 = charges["10_matter"]
    q5m = charges["5bar_matter"]
    qhu = charges["5_Hu"]
    qhd = charges["5bar_Hd"]
    matter_gravity = 3 * (10 * q10 + 5 * q5m) + 5 * qhu + 5 * qhd
    return {
        "su5_squared_z3_mod3": (3 * (3 * q10 + q5m) + qhu + qhd) % 3,
        "gravity_squared_z3_no_rhns_mod3": matter_gravity % 3,
        "gravity_squared_z3_three_rhns_mod3": (matter_gravity + 3 * right_handed_neutrino_charge) % 3,
    }


def derive_z3_witnesses(gate: dict[str, Any]) -> list[dict[str, Any]]:
    source = gate["z3_strict_tier_a_cross_audit"]
    results = []
    for witness in source["witnesses"]:
        charges = witness["charges_mod3"]
        operators = z3_charge_ledger(charges)
        anomaly_residues = z3_anomaly_ledger(charges, witness["right_handed_neutrino_charge_mod3"])
        anomaly_free = all(residue == 0 for residue in anomaly_residues.values())
        operator_pass = (
            all(operators[k] == 0 for k in (
                "up_yukawa_10_10_5Hu",
                "down_yukawa_10_5bar_5barHd",
                "mu_5Hu_5barHd",
            ))
            and all(operators[k] != 0 for k in (
                "dimension4_10_5bar_5bar",
                "dimension4_5bar_5Hu",
            ))
        )
        dirac_nu = charge_mod(3, [
            charges["5bar_matter"],
            charges["5_Hu"],
            witness["right_handed_neutrino_charge_mod3"],
        ]) == 0
        results.append({
            "name": witness["name"],
            "charges_mod3": charges,
            "operator_charge_mod3": operators,
            "anomaly_residues_mod3": anomaly_residues,
            "right_handed_neutrino_charge_mod3": witness["right_handed_neutrino_charge_mod3"],
            "dirac_neutrino_allowed": dirac_nu,
            "anomaly_free_in_cross_audit": anomaly_free,
            "cross_audit_anomaly_flag_matches_recomputation": witness.get("anomaly_free_in_cross_audit") is anomaly_free,
            "strict_tier_a_operator_gate_pass": operator_pass,
        })
    return results


def derive_recommendation(
    z3_witnesses: list[dict[str, Any]],
    z4_g0_passes: bool,
    evidence: dict[str, bool],
) -> str:
    z3_passes = any(
        item["strict_tier_a_operator_gate_pass"]
        and item["dirac_neutrino_allowed"]
        and item["anomaly_free_in_cross_audit"]
        for item in z3_witnesses
    )
    g0_passes = z3_passes or z4_g0_passes
    g1_passes = evidence["g1_compact_geometry_and_exact_group_verified"]
    g2_passes = evidence["g2_exact_global_spectrum_verified"]
    g3_passes = evidence["g3_quantized_flux_and_stabilization_verified"]
    g4_passes = evidence["g4_proton_lifetime_verified"]
    if g0_passes and g1_passes and g2_passes and g3_passes and g4_passes:
        return "GO_GLOBAL_CANDIDATE"
    if g0_passes and g1_passes and g2_passes:
        return "GO_LOCAL_CANDIDATE"
    z3_status = "HOLD_Z3_TIER_A_CHARGE_CLASS" if z3_passes else "OPEN_Z3_CHARGE_CLASS"
    z4_status = "HOLD_Z4_GEOMETRY" if z4_g0_passes else "REVISE_Z4_CHARGE_TARGET"
    return f"{z3_status}; {z4_status}"

def v5_geometry_arithmetic() -> dict[str, int]:
    return {
        "ambient_dimension": 3 + 3,
        "codimension": 2,
        "fourfold_dimension": 3 + 3 - 2,
        "p3_adjunction_coefficient": -4 + 2 + 2,
        "v5_adjunction_coefficient": -2 + 1 + 1,
        "fiber_adjunction_coefficient": -4 + 2 + 2,
        "fiber_degree": 2 * 2,
    }


def derive_handoff(
    gate: dict[str, Any],
    z4_assumptions: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if z4_assumptions is None:
        z4_assumptions = json.loads(Z4_ANOMALY_ASSUMPTIONS_PATH.read_text(encoding="utf-8"))
    charges = gate["target_z4_charge_assignment_mod4"]
    operators = z4_charge_ledger(charges)
    exact_pattern = (
        all(operators[k] == 0 for k in ("up_yukawa_10_10_5Hu", "down_yukawa_10_5bar_5barHd", "mu_5Hu_5barHd"))
        and all(operators[k] != 0 for k in ("dimension4_10_5bar_5bar", "dimension4_5bar_5Hu"))
        and operators["dimension5_10_10_10_5bar"] == 0
    )
    assumptions_match_pinned_manifest = (
        z4_assumptions == SUPPORTED_Z4_ANOMALY_ASSUMPTIONS
        and charges == SUPPORTED_Z4_ANOMALY_ASSUMPTIONS["target_charge_assignment_mod4"]
    )
    try:
        z4_anomalies = z4_anomaly_ledger(charges, z4_assumptions)
    except (KeyError, TypeError, ZeroDivisionError):
        z4_anomalies = None
    z4_anomaly_free_with_declared_rhns = (
        assumptions_match_pinned_manifest
        and z4_anomalies is not None
        and z4_anomalies["su5_squared_z4"] == 0
        and z4_anomalies["gravity_squared_z4_with_declared_rhns"] == 0
    )
    z4_g0_pass = exact_pattern and z4_anomaly_free_with_declared_rhns
    z3_witnesses = derive_z3_witnesses(gate)
    evidence = gate["candidate_stage_evidence"]
    recommendation = derive_recommendation(z3_witnesses, z4_g0_pass, evidence)
    return {
        "candidate_status": "GLOBAL_MODEL_CANDIDATE" if recommendation == "GO_GLOBAL_CANDIDATE" else "LOCAL_MODEL_CANDIDATE" if recommendation == "GO_LOCAL_CANDIDATE" else gate["candidate_status"],
        "current_recommendation": recommendation,
        "candidate_stage_evidence": evidence,
        "g0_charge_class_pass": any(item["strict_tier_a_operator_gate_pass"] and item["dirac_neutrino_allowed"] and item["anomaly_free_in_cross_audit"] for item in z3_witnesses) or z4_g0_pass,
        "g1_geometry_and_exact_group_pass": evidence["g1_compact_geometry_and_exact_group_verified"],
        "g2_exact_global_spectrum_pass": evidence["g2_exact_global_spectrum_verified"],
        "g3_flux_and_stabilization_pass": evidence["g3_quantized_flux_and_stabilization_verified"],
        "g4_proton_lifetime_pass": evidence["g4_proton_lifetime_verified"],
        "named_candidate": gate["named_candidate"]["ambient"] + " complete intersection " + " x ".join(gate["named_candidate"]["complete_intersection_divisor_classes"]),
        "named_z3_candidate": gate["named_z3_candidate"]["ambient"] + " hypersurface " + gate["named_z3_candidate"]["hypersurface_class"],
        "z3_strict_tier_a_charge_witnesses": z3_witnesses,
        "z3_strict_tier_a_charge_witness_count": sum(1 for item in z3_witnesses if item["strict_tier_a_operator_gate_pass"] and item["dirac_neutrino_allowed"] and item["anomaly_free_in_cross_audit"]),
        "z3_literal_order_two_subgroup_available": bool(z3_nontrivial_order_two_residues()),
        "v5_geometry_arithmetic": v5_geometry_arithmetic(),
        "published_compact_4d_z4_geometry_candidate_found": True,
        "candidate_base_is_non_toric": True,
        "candidate_exact_tate_shafarevich_order_independently_verified": evidence["g1_compact_geometry_and_exact_group_verified"],
        "candidate_global_matter_parity_spectrum_verified": evidence["g2_exact_global_spectrum_verified"],
        "z3_nontrivial_order_two_residues": z3_nontrivial_order_two_residues(),
        "z4_target_charge_assignment_mod4": charges,
        "z4_operator_charge_mod4": operators,
        "z4_target_assignment_passes_operator_gate": exact_pattern,
        "z4_anomaly_assumptions": z4_assumptions,
        "z4_anomaly_assumptions_match_pinned_manifest": assumptions_match_pinned_manifest,
        "z4_anomaly_residues_mod4": z4_anomalies,
        "z4_anomaly_free_with_declared_rhns": z4_anomaly_free_with_declared_rhns,
        "z4_target_g0_pass": z4_g0_pass,
        "c1_stabilized_witness_found": evidence["g3_quantized_flux_and_stabilization_verified"],
        "c2_exact_three_family_witness_found": evidence["g2_exact_global_spectrum_verified"],
        "c4_proton_lifetime_witness_found": evidence["g4_proton_lifetime_verified"],
        "runs_authorized": gate["compute"]["runs_authorized"],
        "remote_spend_usd": gate["compute"]["remote_spend_usd"],
    }


def validate_handoff(data: dict[str, Any], gate: dict[str, Any] | None = None) -> bool:
    if gate is None:
        gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    return data == derive_handoff(gate)


def write_handoff() -> dict[str, Any]:
    gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    assumptions = json.loads(Z4_ANOMALY_ASSUMPTIONS_PATH.read_text(encoding="utf-8"))
    data = derive_handoff(gate, assumptions)
    HANDOFF_PATH.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    return data


if __name__ == "__main__":
    write_handoff()
