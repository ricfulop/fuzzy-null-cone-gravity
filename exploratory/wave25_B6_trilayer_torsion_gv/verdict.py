"""Grade-driven overall verdict reducer for Wave 25 Lane B6."""

from __future__ import annotations

VALID_OVERALL_VERDICTS = (
    "B6-RACETRACK-CANDIDATE",
    "B6-CONDITIONAL-TORSION-HOLD",
    "B6-NO-RACETRACK",
    "B6-FAIL",
    "B6-INCOMPLETE",
)


def compute_verdict(metrics: dict[str, object]) -> dict[str, object]:
    lean_ok = metrics.get("lean_pass")
    pins_ok = metrics.get("pins_ok")
    total_pfvs = metrics.get("total_pfvs_evaluated")
    active_racetrack = metrics.get("active_racetrack_count")
    all_even_racetrack = metrics.get("all_even_active_racetrack_count")
    weak_gs_racetrack = metrics.get("weak_gs_racetrack_count")

    for name, val in (
        ("lean_pass", lean_ok),
        ("pins_ok", pins_ok),
    ):
        if type(val) is not bool:
            raise TypeError(f"{name} must be strict bool, got {val!r}")

    for name, val in (
        ("total_pfvs_evaluated", total_pfvs),
        ("active_racetrack_count", active_racetrack),
        ("all_even_active_racetrack_count", all_even_racetrack),
        ("weak_gs_racetrack_count", weak_gs_racetrack),
    ):
        if type(val) is not int or val < 0:
            raise ValueError(f"{name} must be non-negative int, got {val!r}")

    if not pins_ok or not lean_ok:
        overall = "B6-FAIL"
    elif total_pfvs == 0:
        overall = "B6-INCOMPLETE"
    elif active_racetrack == 0:
        overall = "B6-NO-RACETRACK"
    elif all_even_racetrack > 0 and weak_gs_racetrack > 0:
        overall = "B6-RACETRACK-CANDIDATE"
    else:
        overall = "B6-CONDITIONAL-TORSION-HOLD"

    return {
        "overall_verdict": overall,
        "scope": "Dual-Mori racetrack hierarchy and Z2 Freed-Witten admissibility only; exact HKTY GV n_q, uplift, and Link 4 remain OPEN.",
        "metrics": dict(metrics),
    }
