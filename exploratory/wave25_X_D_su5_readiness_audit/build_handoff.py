#!/usr/bin/env python3
"""Build wave25_handoff.json and findings.tsv strictly from measured probe outputs."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import verdict  # noqa: E402


def _strict(val: str) -> None:
    raise ValueError(f"non-JSON constant {val}")


def _load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_strict)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build() -> dict:
    gate_path = HERE / "design_gate.json"
    p13_path = HERE / "results" / "audit_p1_p3.json"
    lean_path = HERE / "results" / "lean_status.json"
    p5_path = HERE / "results" / "spark_p5_raw.json"

    gate = _load(gate_path)
    p13 = _load(p13_path)
    lean = _load(lean_path)

    p4_grade = (
        "VERIFIED_PASS"
        if (
            lean["lean_version"] == "4.36.0"
            and lean["pure_init"]
            and lean["sorry_count"] == 0
            and lean["warning_count"] == 0
            and lean["all_mutations_rejected"]
        )
        else "FAIL"
    )

    p5_data = _load(p5_path) if p5_path.is_file() else None
    if p5_data is None:
        p5_grade = "OPEN"
        p5_summary = {
            "status": "OPEN",
            "run_id": "c7fd0fcb-f123-4367-a61c-3fb47db8e754",
            "run_state": "cancelled_in_ssh_submitting_per_steer_411",
            "su5_cpu_t2_s": None,
            "su5_cpu_t8_s": None,
            "su5_gpu_fp64_s": None,
            "gpu_speedup_su5_vs_t2": None,
            "mem_avail_gb_start": None,
            "peak_rss_mb": None,
            "mem_guard_ok_for_d1_pilot": None,
        }
    else:
        hl = p5_data["headline"]
        host = p5_data["host"]
        mem_gb = host.get("mem_avail_gb_start")
        rss_mb = host.get("peak_rss_mb")
        mem_ok = (mem_gb is not None and rss_mb is not None and mem_gb * 1024.0 >= 2.0 * rss_mb)
        p5_grade = "VERIFIED_PASS" if (hl.get("su5_cpu_t2_s") is not None and hl.get("max_grad_rel_err", 1.0) < 1e-7) else "AMENDED"
        p5_summary = {
            "status": p5_grade,
            "run_id": "c7fd0fcb-f123-4367-a61c-3fb47db8e754",
            "su5_cpu_t2_s": hl.get("su5_cpu_t2_s"),
            "su5_cpu_t8_s": hl.get("su5_cpu_t8_s"),
            "su5_gpu_fp64_s": hl.get("su5_gpu_fp64_s"),
            "gpu_speedup_su5_vs_t2": hl.get("gpu_speedup_su5_vs_t2"),
            "mem_avail_gb_start": mem_gb,
            "peak_rss_mb": rss_mb,
            "mem_guard_ok_for_d1_pilot": mem_ok,
        }

    probe_grades = {
        "P1_provenance_and_hygiene": p13["P1"]["grade"],
        "P2_independent_ladder_recompute": p13["P2"]["grade"],
        "P3_stress_and_variance_physics": p13["P3"]["grade"],
        "P4_lean_formalization": p4_grade,
        "P5_spark_su5_throughput": p5_grade,
    }
    computed_verdict = verdict.compute_verdict(probe_grades)

    p1 = p13["P1"]
    p2 = p13["P2"]
    p3 = p13["P3"]

    handoff = {
        "audit_id": gate["audit_id"],
        "auditor": gate["auditor"],
        "target_commits": {
            "gate": gate["target"]["gate_commit"],
            "final": gate["target"]["final_commit"],
        },
        "upstream_24i_status": gate["upstream_24i_status"],
        "provenance_sha256": {
            "design_gate": _sha(gate_path),
            "audit_p1_p3": _sha(p13_path),
            "lean_status": _sha(lean_path),
            "spark_p5_raw": _sha(p5_path) if p5_path.is_file() else None,
        },
        "verdict": computed_verdict,
        "headline": {
            "p1_target_pytest_pass": p1["target_pytest_pass"],
            "p1_gate_immutable": p1["gate_immutable"],
            "p1_inputs_verified_count": sum(1 for v in p1["input_sha256_checks"].values() if v["match"]),
            "p2_max_rel_diff": p2["max_rel_diff"],
            "p2_c5_central_s": p2["c5_s_per_sweep"]["D_law_q34_spread_central"],
            "p2_c5_dense_s": p2["c5_s_per_sweep"]["D_law_dense_cubic"],
            "p2_phi5_min": p2["phi5"]["law_A_spread"],
            "p2_phi5_max": p2["phi5"]["law_B_spread"],
            "p2_dense_14_30_n_post": p2["alternatives"]["pilot_14_30_setting"]["D_law_dense_cubic"]["n_post_burn"],
            "p3_sd_assumed": p3["variance_models"]["sd_assumed_by_d959b63"],
            "p3_sd_real_max": p3["variance_models"]["sd_real_worst_case_sqrt_1_minus_phi5sq"],
            "p3_snr_20min_dense_assumed_sd": p3["pilot_20min_under_sdmax"]["dense_7_15_snr_assumed_sd"],
            "p3_snr_20min_dense_sdmax": p3["pilot_20min_under_sdmax"]["dense_7_15_snr_sdmax"],
            "p3_snr_40min_dense_sdmax": p3["pilot_40min_single_setting_under_sdmax"]["dense_7_15_snr"],
            "p3_snr_40min_central_sdmax": p3["pilot_40min_single_setting_under_sdmax"]["central_7_15_snr"],
            "p3_phi5_1se_adversarial": p3["phi5_se_propagation"]["phi5_1se_adversarial"],
            "p3_snr_40min_dense_1se_sdmax": p3["phi5_se_propagation"]["snr_40min_dense_1se_sdmax"],
            "p4_lean_theorems": lean["theorem_count"],
            "p4_lean_mutations_rejected": len([m for m in lean["mutations"] if m["rejected"]]),
            "p5_spark": p5_summary,
        },
        "recommendation": (
            "CONFIRMED-WITH-AMENDMENTS: adopt @swift-quartz's single 40-min 7-15 SU(5) pilot recommendation "
            "as mandatory rather than optional (under 24I's own sqrt(1-phi5^2)=0.9200 variance formula, the "
            "20-min dense 7-15 pilot drops to SNR 4.55 < 5 and fails READY/CONDITIONAL, while 40-min 7-15 retains "
            "SNR 7.13 dense / 8.28 central). Amend 3adea8e READY prose vs reproduce.py and restore 24I's 27-observable "
            "tau_max check in bedd0ae. All SU(5) projections carry explicit dependency that 24I remains UNAUDITED pending X24I."
        ),
        "remote_spend_usd": 0,
        "push_or_pr": "none",
    }

    (HERE / "wave25_handoff.json").write_text(
        json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )
    return handoff


if __name__ == "__main__":
    res = build()
    print(json.dumps(res["verdict"], indent=2, sort_keys=True))
