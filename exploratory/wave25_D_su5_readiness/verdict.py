"""Frozen verdict rules for the Wave 25 D-sub SU(5) readiness projection.

These are the rules of design_gate.json (block_size and decision_rules) written as code.
reproduce.py imports them, so the grades in results.json come from this module.
Pure standard library, no file access.

The overall grades refuse incomplete input. A missing or duplicated pilot row, or a
production set that is not exactly one row per mixing scenario, raises instead of grading,
because a silent gap could flip a grade.
"""
import math

MEASURED = "measured_su4_spread"
STRESS = "stress_20"
MEASURED_SU3 = "measured_su3"
MIXING_SCENARIOS = (MEASURED, STRESS, MEASURED_SU3)


def block_size(tau_max):
    """B = max(50, ceil(20 tau_max)), design_gate.json decision_rules.block_size."""
    return max(50, math.ceil(20.0 * tau_max))


def qualifies(n_post, tau_max):
    """A chain qualifies on blocks only if n_post >= 8 B."""
    return n_post >= 8 * block_size(tau_max)


def pilot_verdict(n_post, tau_max, snr_value):
    """Scenario verdict. BLOCKED-MIXING precedes NO-GO-SNR: the SNR bands apply to qualified chains only."""
    if not qualifies(n_post, tau_max):
        return "BLOCKED-MIXING"
    if snr_value < 2.0:
        return "NO-GO-SNR"
    if snr_value < 5.0:
        return "MARGINAL"
    return "QUALIFIES"


def _pilot_verdict_of(rows, cost_law, scenario):
    matches = [r for r in rows if r["cost_law"] == cost_law and r["tau_scenario"] == scenario]
    if len(matches) != 1:
        raise ValueError("expected one pilot row for %s / %s, found %d" % (cost_law, scenario, len(matches)))
    return matches[0]["verdict"]


def pilot_grade(pilot_rows, central, conservative):
    """READY, CONDITIONAL or NOT-READY for the 7-15 pilot.

    Enforced reading (design_gate_errata.json, EG-1): READY needs QUALIFIES under both cost
    laws for the measured SU(4) mixing and also for stress_20 and measured_su3. CONDITIONAL
    needs QUALIFIES under both laws for the measured SU(4) mixing alone.
    """
    laws = (central, conservative)
    measured = [_pilot_verdict_of(pilot_rows, law, MEASURED) == "QUALIFIES" for law in laws]
    if not all(measured):
        return "NOT-READY"
    others = [_pilot_verdict_of(pilot_rows, law, s) == "QUALIFIES"
              for law in laws for s in (STRESS, MEASURED_SU3)]
    return "READY" if all(others) else "CONDITIONAL"


def production_grade(production_rows):
    """PROD-ADEQUATE only if every mixing scenario qualifies under the conservative cost law."""
    if sorted(r["tau_scenario"] for r in production_rows) != sorted(MIXING_SCENARIOS):
        raise ValueError("production rows must be exactly one per mixing scenario")
    if all(r["verdict"] == "QUALIFIES" for r in production_rows):
        return "PROD-ADEQUATE"
    return "PROD-BINDING"
