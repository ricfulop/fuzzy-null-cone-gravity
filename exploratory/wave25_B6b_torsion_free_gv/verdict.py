"""Grade-driven overall verdict reducer for Wave 25 Lane B6b."""

from __future__ import annotations

VALID_OVERALL_VERDICTS = (
    "B6B-EXACT-HKTY-RACETRACK-CANDIDATE",
    "B6B-CONDITIONAL-PARTIAL",
    "B6B-NO-EXACT-RACETRACK",
    "B6B-FAIL",
    "B6B-INCOMPLETE",
)


def compute_verdict(metrics: dict[str, object]) -> dict[str, object]:
    lean_ok = metrics.get("lean_pass")
    pins_ok = metrics.get("pins_ok")
    benchmarks_ok = metrics.get("benchmarks_ok")
    total_pfvs = metrics.get("total_pfvs_evaluated")
    bad_integrability = metrics.get("bad_integrability_count")
    non_integer_gv = metrics.get("non_integer_gv_count")
    exact_pass_cnt = metrics.get("exact_hkty_weak_gs_small_w0_count")
    lp_complete_cnt = metrics.get("lp_complete_pass_count")
    multi_shell_cnt = metrics.get("multi_shell_stable_pass_count")

    for name, val in (
        ("lean_pass", lean_ok),
        ("pins_ok", pins_ok),
        ("benchmarks_ok", benchmarks_ok),
    ):
        if type(val) is not bool:
            raise TypeError(f"{name} must be strict bool, got {val!r}")

    for name, val in (
        ("total_pfvs_evaluated", total_pfvs),
        ("bad_integrability_count", bad_integrability),
        ("non_integer_gv_count", non_integer_gv),
        ("exact_hkty_weak_gs_small_w0_count", exact_pass_cnt),
        ("lp_complete_pass_count", lp_complete_cnt),
        ("multi_shell_stable_pass_count", multi_shell_cnt),
    ):
        if type(val) is not int or val < 0:
            raise ValueError(f"{name} must be non-negative int, got {val!r}")

    if not pins_ok or not lean_ok or not benchmarks_ok or bad_integrability > 0 or non_integer_gv > 0:
        overall = "B6B-FAIL"
    elif total_pfvs == 0:
        overall = "B6B-INCOMPLETE"
    elif exact_pass_cnt == 0:
        overall = "B6B-NO-EXACT-RACETRACK"
    elif lp_complete_cnt > 0 and multi_shell_cnt > 0:
        overall = "B6B-EXACT-HKTY-RACETRACK-CANDIDATE"
    else:
        overall = "B6B-CONDITIONAL-PARTIAL"

    return {
        "overall_verdict": overall,
        "scope": (
            "Exact genus-0 HKTY Picard-Fuchs GV racetrack stabilization of tau and torsion-free "
            "Br(X)=0 only; Kahler modulus stabilization, uplift, Case-I/flavor-D7 C2 SM quiver, "
            "and Link 4 Gate 5 remain OPEN."
        ),
        "metrics": dict(metrics),
    }
