"""Small exact charge gate for the Wave 25 C3 preflight."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"
HANDOFF_PATH = HERE / "handoff.json"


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


def derive_handoff(gate: dict[str, Any]) -> dict[str, Any]:
    charges = gate["target_z4_charge_assignment_mod4"]
    operators = z4_charge_ledger(charges)
    exact_pattern = (
        all(operators[k] == 0 for k in ("up_yukawa_10_10_5Hu", "down_yukawa_10_5bar_5barHd", "mu_5Hu_5barHd"))
        and all(operators[k] != 0 for k in ("dimension4_10_5bar_5bar", "dimension4_5bar_5Hu"))
        and operators["dimension5_10_10_10_5bar"] == 0
    )
    return {
        "candidate_status": gate["candidate_status"],
        "current_recommendation": gate["current_recommendation"],
        "named_candidate": gate["named_candidate"]["ambient"] + " complete intersection " + " x ".join(gate["named_candidate"]["complete_intersection_divisor_classes"]),
        "v5_geometry_arithmetic": v5_geometry_arithmetic(),
        "published_compact_4d_z4_geometry_candidate_found": True,
        "candidate_base_is_non_toric": True,
        "candidate_exact_tate_shafarevich_order_independently_verified": False,
        "candidate_global_matter_parity_spectrum_verified": False,
        "z3_nontrivial_order_two_residues": z3_nontrivial_order_two_residues(),
        "z4_target_charge_assignment_mod4": charges,
        "z4_operator_charge_mod4": operators,
        "z4_target_assignment_passes_operator_gate": exact_pattern,
        "c1_stabilized_witness_found": False,
        "c2_exact_three_family_witness_found": False,
        "c4_proton_lifetime_witness_found": False,
        "runs_authorized": gate["compute"]["runs_authorized"],
        "remote_spend_usd": gate["compute"]["remote_spend_usd"],
    }


def validate_handoff(data: dict[str, Any], gate: dict[str, Any] | None = None) -> bool:
    if gate is None:
        gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    return data == derive_handoff(gate)


def write_handoff() -> dict[str, Any]:
    gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    data = derive_handoff(gate)
    HANDOFF_PATH.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    return data


if __name__ == "__main__":
    write_handoff()
