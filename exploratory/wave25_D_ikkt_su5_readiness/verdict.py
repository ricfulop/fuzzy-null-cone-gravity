"""Frozen verdict reducer for Wave 25 Lane D1-direct (massless IKKT SU(5) readiness & DGX Spark FP64 benchmark).

All top-level and benchmark verdicts are computed strictly from per-item grades,
never hard-coded (Erratum 33 reachability rule & Erratum 51 grade-driven verdict rule).
"""
from __future__ import annotations

from typing import Dict, Any

REQUIRED_SU5_KEYS = (
    "kernel_cross_check",
    "negative_fermion",
    "negative_truncation",
    "d4_exporter_control",
    "calibration_su2_su3",
    "su5_mixing_checkpoint",
    "su5_mobility",
    "su5_phase_snr",
    "su5_ward",
    "su5_start_agreement",
    "su5_block_stability",
    "su5_cutoff_stability",
)

REQUIRED_SPARK_KEYS = (
    "spark_fp64_parity",
    "spark_gpu_beats_cpu_at_n5",
    "spark_run_completed",
)

VALID_ITEM_GRADES = {"PASS", "MARGINAL", "FAIL", "INCOMPLETE", "OPEN"}


def _check_grades(grades: Dict[str, str], required: tuple[str, ...]) -> None:
    missing = [k for k in required if k not in grades]
    if missing:
        raise ValueError(f"Missing required grade keys: {missing}")
    bad = {k: grades[k] for k in required if grades[k] not in VALID_ITEM_GRADES}
    if bad:
        raise ValueError(f"Invalid item grade values: {bad}")


def reduce_su5_verdict(grades: Dict[str, str]) -> str:
    """Compute top-level SU(5) readiness verdict strictly from frozen per-item grades."""
    _check_grades(grades, REQUIRED_SU5_KEYS)

    # 1. Kernel, negative controls, D4 synthetic control, or small-N calibration failure.
    kernel_keys = (
        "kernel_cross_check",
        "negative_fermion",
        "negative_truncation",
        "d4_exporter_control",
        "calibration_su2_su3",
    )
    if any(grades[k] == "FAIL" for k in kernel_keys):
        return "SU5-KERNEL-FAIL"
    if any(grades[k] in ("INCOMPLETE", "OPEN") for k in kernel_keys):
        return "SU5-INCOMPLETE"

    # 2. 40% mixing checkpoint stop (per @swift-quartz #96 tau_max > 20.3 dense floor).
    if grades["su5_mixing_checkpoint"] == "FAIL":
        return "SU5-BLOCKED-MIXING"

    # 3. Decisive direct SU(5) failure after qualified mobility:
    #    either phase SNR < 2.0 (FAIL) or independent starts diverge after mobility (FAIL).
    if grades["su5_mobility"] == "PASS":
        if grades["su5_phase_snr"] == "FAIL" or grades["su5_start_agreement"] == "FAIL":
            return "SU5-SIGN-DECAY-SWITCH-TO-SOLVER"

    # 4. Missing mobility, checkpoint, or failed/incomplete Ward prevents qualification.
    if (
        grades["su5_mixing_checkpoint"] != "PASS"
        or grades["su5_mobility"] != "PASS"
        or grades["su5_ward"] != "PASS"
    ):
        return "SU5-INCOMPLETE"

    # 5. Remaining required items must not be INCOMPLETE/OPEN for a GO or MARGINAL verdict.
    post_mobility = (
        "su5_phase_snr",
        "su5_start_agreement",
        "su5_block_stability",
        "su5_cutoff_stability",
    )
    if any(grades[k] in ("INCOMPLETE", "OPEN") for k in post_mobility):
        return "SU5-INCOMPLETE"

    # 6. All PASS -> SU5-REWEIGHT-GO.
    if all(grades[k] == "PASS" for k in post_mobility):
        return "SU5-REWEIGHT-GO"

    # 7. Marginal phase SNR (2 <= SNR < 5) or a single secondary robustness issue.
    secondary_issues = sum(
        1 for k in ("su5_block_stability", "su5_cutoff_stability") if grades[k] != "PASS"
    )
    if grades["su5_start_agreement"] == "PASS" and grades["su5_phase_snr"] in ("PASS", "MARGINAL"):
        if secondary_issues <= 1:
            return "SU5-REWEIGHT-MARGINAL-PREP-SOLVER"

    return "SU5-INCOMPLETE"


def reduce_spark_verdict(grades: Dict[str, str]) -> str:
    """Compute DGX Spark FP64 throughput benchmark verdict strictly from per-item grades."""
    _check_grades(grades, REQUIRED_SPARK_KEYS)

    if grades["spark_run_completed"] != "PASS":
        return "SPARK-BENCH-UNAVAILABLE"
    if grades["spark_fp64_parity"] != "PASS":
        return "SPARK-FP64-PARITY-FAIL"
    if grades["spark_gpu_beats_cpu_at_n5"] == "PASS":
        return "SPARK-FP64-VERIFIED-SPEEDUP"
    return "SPARK-FP64-VERIFIED-CPU-FASTER"


def reduce_all(grades: Dict[str, str]) -> Dict[str, Any]:
    """Return both computed verdicts and Link 2 status summary."""
    su5_v = reduce_su5_verdict(grades)
    sp_v = reduce_spark_verdict(grades)
    return {
        "su5_verdict": su5_v,
        "spark_verdict": sp_v,
        "core_link2_status": "PARTIAL",
        "gate4_status": "OPEN",
        "dgx_spark_production_spec_ready": (
            su5_v in ("SU5-REWEIGHT-GO", "SU5-REWEIGHT-MARGINAL-PREP-SOLVER", "SU5-SIGN-DECAY-SWITCH-TO-SOLVER")
            and sp_v in ("SPARK-FP64-VERIFIED-SPEEDUP", "SPARK-FP64-VERIFIED-CPU-FASTER")
        ),
    }
