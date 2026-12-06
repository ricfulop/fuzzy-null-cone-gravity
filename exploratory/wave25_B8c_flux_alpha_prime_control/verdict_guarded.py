"""Guarded B8c verdict reducer (B8c-AMD-01), closing @swift-basalt #3432 reachability.

Preserves frozen 2f3d0155 verdict.py byte-immutable while making all 4 declared
B8c verdict classes reachable, unambiguous, and fail-closed.
"""
from __future__ import annotations

from typing import Any

from verdict import REQUIRED_GATES, REQUIRED_TASKS, VALID_VERDICTS, _require_bool

CHAMBER_SCOPE_STATUSES: tuple[str, ...] = ("OBSTRUCTED", "CONDITIONAL", "CERTIFIED")


def reduce_b8c_verdict_guarded(
    task_status: dict[str, str],
    physics_gates: dict[str, Any],
    chamber_scope_status: str = "OBSTRUCTED",
    stabilized_chamber_available: bool = False,
) -> dict[str, Any]:
    """Fail-closed 4-class B8c verdict reducer with explicit chamber_scope_status.

    Reachable classes:
      - BLOCKED: incomplete C1-C6 tasks or foundational pins/controls False.
      - FULL_B8C_FLUX_AND_ALPHA_PRIME_CERTIFIED: chamber_scope_status=='CERTIFIED',
        stabilized_chamber_available=True, and kklt_stabilized_chamber_passed_controls=True.
      - FLUX_BOUND_AND_CONTROLS_CONDITIONAL: chamber_scope_status=='CONDITIONAL',
        stabilized_chamber_available=False, and kklt_stabilized_chamber_passed_controls=False
        (for pending chambers such as R69 or high-L KS_106_4_17 awaiting B8a/B8b solve).
      - FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED: chamber_scope_status=='OBSTRUCTED' and
        kklt_stabilized_chamber_passed_controls=False (e.g. KS_74_4_04 M-lattice/BBHL
        obstruction or a stabilized chamber failing alpha'/BBHL/GV controls).
    """
    if type(stabilized_chamber_available) is not bool:
        raise TypeError(
            f"stabilized_chamber_available must be bool, got {type(stabilized_chamber_available).__name__}"
        )
    if type(chamber_scope_status) is not str or chamber_scope_status not in CHAMBER_SCOPE_STATUSES:
        raise ValueError(
            f"chamber_scope_status must be one of {CHAMBER_SCOPE_STATUSES}, got {chamber_scope_status!r}"
        )

    missing_tasks = [t for t in REQUIRED_TASKS if t not in task_status]
    if missing_tasks:
        raise KeyError(f"Missing required tasks: {missing_tasks}")

    g = {k: _require_bool(physics_gates, k) for k in REQUIRED_GATES}
    passed_ctrl = g["kklt_stabilized_chamber_passed_controls"]

    if passed_ctrl and not stabilized_chamber_available:
        raise ValueError(
            "Contradictory B8c gates: kklt_stabilized_chamber_passed_controls=True requires stabilized_chamber_available=True"
        )
    if chamber_scope_status == "CERTIFIED" and not (stabilized_chamber_available and passed_ctrl):
        raise ValueError(
            "Contradictory B8c state: chamber_scope_status='CERTIFIED' requires stabilized_chamber_available=True and kklt_stabilized_chamber_passed_controls=True"
        )
    if chamber_scope_status != "CERTIFIED" and passed_ctrl:
        raise ValueError(
            f"Contradictory B8c state: kklt_stabilized_chamber_passed_controls=True cannot pair with chamber_scope_status={chamber_scope_status!r}"
        )
    if chamber_scope_status == "CONDITIONAL" and stabilized_chamber_available:
        raise ValueError(
            "Contradictory B8c state: chamber_scope_status='CONDITIONAL' cannot have stabilized_chamber_available=True"
        )

    all_tasks_done = all(task_status[t] == "COMPLETED" for t in REQUIRED_TASKS)
    base_controls_ok = (
        g["upstream_pins_and_quarantine_verified"]
        and g["b6b_to_b7_primal_fan_binding_verified"]
        and g["ks74_04_m_lattice_101_3_obstruction_certified"]
        and g["ks74_04_contracted_bulk_t82_locked_positive"]
        and g["bbhl_negative_xi_lvs_obstructed"]
        and g["worldsheet_gv_and_alpha_prime_control_evaluated"]
        and g["high_l_intake_evaluated"]
        and g["lean_pure_init_and_zero_import_verified"]
    )

    if not (all_tasks_done and base_controls_ok):
        verdict = "BLOCKED"
        alpha_prime_gv_control_certified = False
        reason = "Incomplete C1-C6 tasks or failed foundational pins/obstruction/Lean controls."
    elif chamber_scope_status == "CERTIFIED":
        verdict = "FULL_B8C_FLUX_AND_ALPHA_PRIME_CERTIFIED"
        alpha_prime_gv_control_certified = True
        reason = "All B6b flux bindings, exact M-lattice checks, and stabilized-chamber alpha'/BBHL/GV controls certified."
    elif chamber_scope_status == "CONDITIONAL":
        verdict = "FLUX_BOUND_AND_CONTROLS_CONDITIONAL"
        alpha_prime_gv_control_certified = False
        reason = "Fluxes and M-lattice/BBHL controls bound cleanly; candidate chamber stabilization (e.g. R69 or high-L KS_106_4_17) remains conditional on B8a/B8b."
    else:
        verdict = "FLUX_BOUND_AND_ALPHA_PRIME_OBSTRUCTED"
        alpha_prime_gv_control_certified = False
        reason = (
            "Candidate chamber failed alpha'/BBHL/GV controls."
            if stabilized_chamber_available
            else "B6b flux bindings and exact M-lattice/BBHL/contracted-cone obstructions certified; no aligned alpha'-controlled KKLT/LVS chamber exists on KS_74_4_04."
        )

    assert verdict in VALID_VERDICTS
    return {
        "verdict": verdict,
        "chamber_scope_status": chamber_scope_status,
        "alpha_prime_gv_control_certified": alpha_prime_gv_control_certified,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "reason": reason,
    }
