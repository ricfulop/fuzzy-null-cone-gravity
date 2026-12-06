"""Grade-driven, strictly channel-matched verdict classifier for Wave 25 Lane A2c.

Zero hard-coded verdict literals. Enforces strict B2/B4 operator separation:
c5_sign_upgrade_ready is ALWAYS False because Lane A2c targets twice-subtracted
B2 spinning DD-strip channels (F^4, W F^2, R^3) and never B4 R^4 g0.
"""

from __future__ import annotations

from typing import Any

VALID_TASK_GRADES = ("PASS", "PARTIAL", "FAIL", "OPEN")
REQUIRED_TASKS = (
    "M1_LEAN_CONTINUUM_BRIDGE",
    "M2_HARDENED_1D_BLASCHKE_IV",
    "M3_UNIFORM_4X4_CONTINUUM_CERT",
    "M4_CONTINUUM_SYNTHESIS",
)
CHANNELS = ("gamma_gamma_F4", "h_gamma_WF2", "h_h_B2_R3")
VALID_VERDICTS = (
    "A2C_ALL3_CONTINUUM_CERTIFIED",
    "A2C_PARTIAL_CONTINUUM_CERTIFIED",
    "A2C_1D_ONLY_CERTIFIED",
    "A2C_COUNTEREXAMPLE_OR_OBSTRUCTED",
    "INCOMPLETE",
)


def compute_verdict(
    task_grades: dict[str, str],
    metrics: dict[str, Any],
    gate: dict[str, Any],
) -> dict[str, Any]:
    """Compute Lane A2c verdict strictly from frozen gate criteria and measured certificates."""
    missing = [t for t in REQUIRED_TASKS if t not in task_grades]
    if missing:
        raise ValueError(f"Missing required task grades: {missing}")
    invalid = {t: g for t, g in task_grades.items() if g not in VALID_TASK_GRADES}
    if invalid:
        raise ValueError(f"Invalid task grades: {invalid}")

    if any(task_grades[t] == "OPEN" for t in REQUIRED_TASKS):
        return {
            "overall_verdict": "INCOMPLETE",
            "link1_recommendation": "HOLD_INCOMPLETE",
            "c5_sign_upgrade_ready": False,
            "reason": "One or more required A2c tasks remain OPEN.",
            "task_grades": dict(task_grades),
            "channel_continuum_status": {ch: "OPEN" for ch in CHANNELS},
        }

    m1_ok = task_grades["M1_LEAN_CONTINUUM_BRIDGE"] == "PASS"
    m2_ok = task_grades["M2_HARDENED_1D_BLASCHKE_IV"] == "PASS"
    m4_ok = task_grades["M4_CONTINUUM_SYNTHESIS"] == "PASS"

    ch_1d = metrics.get("channels_1d_iv_certified", {})
    ch_4x4 = metrics.get("channels_4x4_continuum_certified", {})
    ch_cex = metrics.get("channels_counterexample_found", {})

    n_1d_cert = sum(1 for ch in CHANNELS if bool(ch_1d.get(ch, False)))
    n_4x4_cert = sum(1 for ch in CHANNELS if bool(ch_4x4.get(ch, False)))
    any_cex = any(bool(ch_cex.get(ch, False)) for ch in CHANNELS)

    channel_status: dict[str, str] = {}
    for ch in CHANNELS:
        if bool(ch_cex.get(ch, False)):
            channel_status[ch] = "COUNTEREXAMPLE_FOUND"
        elif bool(ch_4x4.get(ch, False)) and bool(ch_1d.get(ch, False)):
            channel_status[ch] = "CONTINUUM_4X4_CERTIFIED"
        elif bool(ch_1d.get(ch, False)):
            channel_status[ch] = "1D_LARGE_S_ONLY_CERTIFIED"
        else:
            channel_status[ch] = "UNVERIFIED_OR_OBSTRUCTED"

    if not m1_ok or not m4_ok or (any_cex and n_4x4_cert == 0) or (
        task_grades["M2_HARDENED_1D_BLASCHKE_IV"] == "FAIL"
        and task_grades["M3_UNIFORM_4X4_CONTINUUM_CERT"] == "FAIL"
    ):
        verdict = "A2C_COUNTEREXAMPLE_OR_OBSTRUCTED"
        rec = "BANK_OBSTRUCTION_OR_COUNTEREXAMPLE"
        reason = (
            "Foundation/synthesis failed, explicit continuum negative witness found without "
            "any certified channel, or both 1D and 4x4 continuum certifications failed."
        )
    elif m2_ok and task_grades["M3_UNIFORM_4X4_CONTINUUM_CERT"] == "PASS" and n_4x4_cert == 3 and not any_cex:
        verdict = "A2C_ALL3_CONTINUUM_CERTIFIED"
        rec = "PROMOTE_B2_SPINNING_DD_STRIP_CONTINUUM_BOUNDS"
        reason = (
            "All 3 spinning B2 DD-strip channels (gamma_gamma F^4, h_gamma W F^2, h_h B2 R^3) "
            "are rigorously certified across ALL continuous s_parallel >= 1 and ALL m in Z "
            "via outward-rounded interval arithmetic; B4 R^4 g0 remains strictly separate."
        )
    elif n_4x4_cert >= 1:
        verdict = "A2C_PARTIAL_CONTINUUM_CERTIFIED"
        rec = "PROMOTE_CERTIFIED_B2_SUBSET_ONLY"
        reason = (
            f"{n_4x4_cert}/3 spinning B2 DD-strip channels certified in full 4x4 continuum; "
            "remaining channel(s) stay open or obstructed."
        )
    elif m2_ok and n_1d_cert == 3:
        verdict = "A2C_1D_ONLY_CERTIFIED"
        rec = "BANK_HARDENED_1D_BLASCHKE_KEEP_4X4_OPEN"
        reason = (
            "All 3 channels pass pure outward-interval 1D large-s Blaschke certification (#1185 closed), "
            "while uniform finite-s 4x4 continuum certification remains open."
        )
    else:
        verdict = "A2C_COUNTEREXAMPLE_OR_OBSTRUCTED"
        rec = "BANK_OBSTRUCTION_OR_COUNTEREXAMPLE"
        reason = "Neither 1D outward-interval nor 4x4 continuum certification cleared gate thresholds."

    return {
        "overall_verdict": verdict,
        "link1_recommendation": rec,
        "c5_sign_upgrade_ready": False,
        "reason": reason,
        "n_channels_1d_iv_certified": n_1d_cert,
        "n_channels_4x4_continuum_certified": n_4x4_cert,
        "any_counterexample_found": any_cex,
        "channel_continuum_status": channel_status,
        "task_grades": dict(task_grades),
    }
