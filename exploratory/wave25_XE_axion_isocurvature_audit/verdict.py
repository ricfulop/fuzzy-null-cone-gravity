"""Grade-driven verdict reducer for Wave 25 X-E-AxionIso cross-lab audit.

Pre-registered alongside design_gate.json prior to running any audit checks.
All overall audit verdicts are computed strictly from the six probe grades
(P1..P6) with zero hard-coded verdict literals in production paths.
"""

from __future__ import annotations

from collections import Counter
from typing import Any, Mapping

PROBE_IDS: tuple[str, ...] = (
    "P1_provenance_and_hygiene",
    "P2_primary_sources",
    "P3_independent_numeric_replay",
    "P4_adversarial_edge_and_physics_scope",
    "P5_eschema_contract_alignment",
    "P6_lean_formalization",
)

VALID_GRADES: frozenset[str] = frozenset(
    {
        "VERIFIED_PASS",
        "CONFIRMED_WITH_CORRECTIONS",
        "MAJOR_DEFECT",
        "CRITICAL_DEFECT",
        "OPEN",
    }
)

VALID_VERDICTS: tuple[str, ...] = (
    "CONFIRMED",
    "CONFIRMED-WITH-CORRECTIONS",
    "AMENDED",
    "HOLD",
    "REFUTED",
)


def compute_audit_verdict(probe_grades: Mapping[str, str]) -> dict[str, Any]:
    """Compute overall audit verdict and severity counts from P1..P6 grades.

    Precedence:
      1. REFUTED if any probe is CRITICAL_DEFECT
      2. HOLD if any probe is OPEN (and none CRITICAL_DEFECT)
      3. AMENDED if any probe is MAJOR_DEFECT (and none CRITICAL_DEFECT/OPEN)
      4. CONFIRMED-WITH-CORRECTIONS if any probe is CONFIRMED_WITH_CORRECTIONS
      5. CONFIRMED if all six probes are VERIFIED_PASS
    """
    if not isinstance(probe_grades, Mapping):
        raise ValueError("probe_grades must be a mapping")
    keys = set(probe_grades.keys())
    expected = set(PROBE_IDS)
    if keys != expected:
        missing = sorted(expected - keys)
        extra = sorted(keys - expected)
        raise ValueError(
            f"probe_grades key mismatch (missing={missing}, extra={extra})"
        )

    ordered_grades: dict[str, str] = {}
    for pid in PROBE_IDS:
        grade = probe_grades[pid]
        if not isinstance(grade, str) or grade not in VALID_GRADES:
            raise ValueError(f"invalid grade {grade!r} for probe {pid!r}")
        ordered_grades[pid] = grade

    counts_raw = Counter(ordered_grades.values())
    severity_counts = {
        "VERIFIED_PASS": counts_raw.get("VERIFIED_PASS", 0),
        "CONFIRMED_WITH_CORRECTIONS": counts_raw.get("CONFIRMED_WITH_CORRECTIONS", 0),
        "MAJOR_DEFECT": counts_raw.get("MAJOR_DEFECT", 0),
        "CRITICAL_DEFECT": counts_raw.get("CRITICAL_DEFECT", 0),
        "OPEN": counts_raw.get("OPEN", 0),
    }

    if severity_counts["CRITICAL_DEFECT"] > 0:
        overall = "REFUTED"
    elif severity_counts["OPEN"] > 0:
        overall = "HOLD"
    elif severity_counts["MAJOR_DEFECT"] > 0:
        overall = "AMENDED"
    elif severity_counts["CONFIRMED_WITH_CORRECTIONS"] > 0:
        overall = "CONFIRMED-WITH-CORRECTIONS"
    else:
        overall = "CONFIRMED"

    return {
        "overall_verdict": overall,
        "severity_counts": severity_counts,
        "probe_grades": ordered_grades,
    }


def check_reachability(witnesses: Mapping[str, Mapping[str, str]]) -> dict[str, str]:
    """Verify that frozen synthetic witness vectors hit every declared verdict."""
    if not isinstance(witnesses, Mapping):
        raise ValueError("witnesses must be a mapping")
    if set(witnesses.keys()) != set(VALID_VERDICTS):
        raise ValueError(
            f"witnesses must cover exactly {list(VALID_VERDICTS)}, got {sorted(witnesses.keys())}"
        )
    observed: dict[str, str] = {}
    for expected_verdict in VALID_VERDICTS:
        res = compute_audit_verdict(witnesses[expected_verdict])
        actual = res["overall_verdict"]
        if actual != expected_verdict:
            raise AssertionError(
                f"reachability witness {expected_verdict!r} evaluated to {actual!r}"
            )
        observed[expected_verdict] = actual
    return observed
