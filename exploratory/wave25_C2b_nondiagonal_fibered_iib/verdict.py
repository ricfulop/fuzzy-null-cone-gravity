"""Grade-driven reachable verdict reducer for Wave 25 C2b (Non-Diagonal Fibered IIB).

Strict compliance with Errata 33, 51, 56, 63:
- Every track verdict is computed dynamically from per-task grades (never hard-coded).
- Every verdict class in design_gate.json is reachable on valid concrete grade inputs.
- Mutating a single critical item grade flips the emitted track verdict.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"


def load_gate(path: Path = GATE_PATH) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def validate_grades(grades: dict[str, str], gate: dict[str, Any] | None = None) -> None:
    gate = gate if gate is not None else load_gate()
    spec = gate["tasks"]
    missing = [k for k in spec if k not in grades]
    extra = [k for k in grades if k not in spec]
    if missing or extra:
        raise ValueError(f"Grade keys mismatch: missing={missing}, extra={extra}")
    for task_id, cfg in spec.items():
        val = grades[task_id]
        if val not in cfg["allowed_grades"]:
            raise ValueError(
                f"Invalid grade {val!r} for {task_id}; allowed={cfg['allowed_grades']}"
            )


def compute_verdict(grades: dict[str, str], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Compute the C2b track verdict purely from validated per-task grades."""
    gate = gate if gate is not None else load_gate()
    validate_grades(grades, gate)

    t1 = grades["T1_fibred_lvs_inheritance"]
    t2 = grades["T2_plvs_loop_control_and_axion_nogo"]
    t3 = grades["T3_poly249_exact_sugra_and_np_lifting"]
    t4 = grades["T4_nondiagonal_kklt_racetrack_and_coupled"]
    t5 = grades["T5_chiral_d7_tadpole_and_link4_handoff"]
    t6 = grades["T6_lean_and_independent_crosscheck"]

    # Any incomplete task or failed verification/cross-check blocks certification.
    if any(g == "OPEN" for g in grades.values()) or t6 != "PASS":
        verdict = "INCOMPLETE"
        reason = "At least one task is OPEN or Lean/independent cross-check did not PASS."
    else:
        # Unconditional C1 preflight PASS requires a fully controlled positive-Hessian
        # non-diagonal C1 mechanism (T1 coupled escape, T2 perturbative escape,
        # T3 controlled C1, or T4 strict positive Hessian) together with PASS on T5.
        has_unconditional_c1 = (
            t1 == "COUPLED_ESCAPE_FOUND"
            or t2 == "ESCAPED_PERTURBATIVE"
            or t3 == "PASS_CONTROLLED_C1"
            or t4 == "PASS_POSITIVE_HESSIAN"
        )
        # Conditional C1 survival: e.g., non-diagonal KKLT/racetrack or magnetized-NP
        # pLVS clears stretch/control/BF/Hessian conditionally on divisor rigidification
        # or PFV |W0| construction, and T5 is not FAIL.
        has_conditional_c1 = (
            t3 == "CONDITIONAL_NP_LIFTING"
            or t4 == "CONDITIONAL_ADS_SUSY"
        )

        if has_unconditional_c1 and t5 == "PASS":
            verdict = "GO_C1_PREFLIGHT"
            reason = (
                "At least one non-diagonal fibered IIB mechanism passes all C1 control, "
                "stretch, axion-lifting, and positive-Hessian gates with T5 PASS and T6 PASS."
            )
        elif (has_unconditional_c1 and t5 == "CONDITIONAL") or (
            has_conditional_c1 and t5 in ("PASS", "CONDITIONAL")
        ):
            verdict = "CONDITIONAL_C1_C2_OPEN"
            reason = (
                "Pure perturbative pLVS and decoupled fibered LVS are obstructed within scope, "
                "while a non-diagonal non-perturbative/rigidified completion survives "
                "conditionally pending explicit divisor rigidification, PFV |W0|, or C2 spectrum."
            )
        else:
            verdict = "SCOPED_OBSTRUCTION"
            reason = (
                "Every tested non-diagonal fibered IIB mechanism failed control, stretch, "
                "axion-lifting, Hessian, or orientifold/chiral consistency within scope."
            )

    if verdict not in gate["verdict_classes"]:
        raise RuntimeError(f"Emitted verdict {verdict!r} not in frozen verdict_classes")

    return {
        "verdict": verdict,
        "reason": reason,
        "grades": dict(grades),
        "link3_status_delta": "C1_PREFLIGHT_UNBLOCKED" if verdict == "GO_C1_PREFLIGHT" else "OPEN_PARTIAL",
    }


def synthetic_reachability_witnesses() -> dict[str, dict[str, str]]:
    """Concrete grade vectors proving every frozen verdict class is reachable (Erratum 33)."""
    return {
        "GO_C1_PREFLIGHT": {
            "T1_fibred_lvs_inheritance": "INHERITED_WITH_COUPLED_TEST",
            "T2_plvs_loop_control_and_axion_nogo": "OBSTRUCTED_PURE_PERTURBATIVE",
            "T3_poly249_exact_sugra_and_np_lifting": "CONDITIONAL_NP_LIFTING",
            "T4_nondiagonal_kklt_racetrack_and_coupled": "PASS_POSITIVE_HESSIAN",
            "T5_chiral_d7_tadpole_and_link4_handoff": "PASS",
            "T6_lean_and_independent_crosscheck": "PASS",
        },
        "CONDITIONAL_C1_C2_OPEN": {
            "T1_fibred_lvs_inheritance": "INHERITED_WITH_COUPLED_TEST",
            "T2_plvs_loop_control_and_axion_nogo": "OBSTRUCTED_PURE_PERTURBATIVE",
            "T3_poly249_exact_sugra_and_np_lifting": "OBSTRUCTED_CONTROL",
            "T4_nondiagonal_kklt_racetrack_and_coupled": "CONDITIONAL_ADS_SUSY",
            "T5_chiral_d7_tadpole_and_link4_handoff": "CONDITIONAL",
            "T6_lean_and_independent_crosscheck": "PASS",
        },
        "SCOPED_OBSTRUCTION": {
            "T1_fibred_lvs_inheritance": "INHERITED_WITH_COUPLED_TEST",
            "T2_plvs_loop_control_and_axion_nogo": "OBSTRUCTED_PURE_PERTURBATIVE",
            "T3_poly249_exact_sugra_and_np_lifting": "OBSTRUCTED_CONTROL",
            "T4_nondiagonal_kklt_racetrack_and_coupled": "OBSTRUCTED",
            "T5_chiral_d7_tadpole_and_link4_handoff": "FAIL",
            "T6_lean_and_independent_crosscheck": "PASS",
        },
        "INCOMPLETE": {
            "T1_fibred_lvs_inheritance": "INHERITED_WITH_COUPLED_TEST",
            "T2_plvs_loop_control_and_axion_nogo": "OBSTRUCTED_PURE_PERTURBATIVE",
            "T3_poly249_exact_sugra_and_np_lifting": "OPEN",
            "T4_nondiagonal_kklt_racetrack_and_coupled": "CONDITIONAL_ADS_SUSY",
            "T5_chiral_d7_tadpole_and_link4_handoff": "PASS",
            "T6_lean_and_independent_crosscheck": "PASS",
        },
    }
