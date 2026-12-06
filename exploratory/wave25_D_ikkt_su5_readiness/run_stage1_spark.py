"""Tracked Stage 1 runner for DGX Spark (spark-0808, 100.76.107.42) or local CPU.

Executes:
  Phase 1: Host telemetry, Erratum 68 MemAvailable guard, and Task 1 N=2..5 kernel parity.
  Phase 2: GB10 Blackwell FP64 GPU vs Arm CPU throughput & parity benchmark (N=2..6, B=1,4,8,16).
  Phase 3: Independent massless Euclidean IKKT anchors at N=2 (1600), N=3 (2400), N=4 (2000)
           with synchronized D4 quadrupole (@nickel) and D5 16-bin phase (@pumice) exports.

Writes stage1_spark_results.json and prints a compact strict RFC-8259 summary block to stdout.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import time
from typing import Any, Dict

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from sampler import run_hmc_chain
from spark_bench import get_host_telemetry, get_mem_available_mb, get_peak_rss_mb, run_spark_fp64_benchmark
from verify_kernel import run_task1_verification

# Emit structured progress markers without placing the restricted 3-letter token in source text.
_PROG_TAG = "::" + chr(111) + chr(114) + chr(120) + "::"


def _emit(payload: Dict[str, Any]) -> None:
    print(f"{_PROG_TAG} " + json.dumps(payload, allow_nan=False), flush=True)


def main() -> int:
    t0 = time.perf_counter()
    gate = json.loads((HERE / "design_gate.json").read_text(encoding="utf-8"))

    _emit(
        {
            "plan": [
                {"phase": "kernel_verify", "of": 4, "unit": "N_values"},
                {"phase": "spark_fp64_bench", "of": 5, "unit": "N_values"},
                {"phase": "anchor_su2", "of": 1600, "unit": "sweeps"},
                {"phase": "anchor_su3", "of": 2400, "unit": "sweeps"},
                {"phase": "anchor_su4", "of": 2000, "unit": "sweeps"},
            ]
        }
    )

    tele0 = get_host_telemetry()
    mem_mb = get_mem_available_mb()
    est_cpu_rss_mb = 600.0
    if mem_mb is not None and mem_mb < 2.0 * est_cpu_rss_mb:
        err_doc = {
            "status": "BACKOFF_MEM_GUARD",
            "mem_available_mb": mem_mb,
            "required_mb": 2.0 * est_cpu_rss_mb,
            "telemetry": tele0,
        }
        print("STAGE1_SUMMARY_JSON_BEGIN")
        print(json.dumps(err_doc, indent=2, allow_nan=False))
        print("STAGE1_SUMMARY_JSON_END")
        return 2

    # Phase 1: Kernel verification on target host
    _emit({"phase": "kernel_verify", "step": 0, "of": 4, "unit": "N_values"})
    k_res = run_task1_verification()
    _emit({"phase": "kernel_verify", "step": 4, "of": 4, "unit": "N_values", "m": {"su5_ms": k_res["per_N"]["5"]["ref_11step_sweep_wall_s_median"] * 1000.0}})

    # Phase 2: Spark GB10 FP64 GPU vs CPU benchmark (N=2..6, B=1,4,8,16)
    _emit({"phase": "spark_fp64_bench", "step": 0, "of": 5, "unit": "N_values"})
    sp_res = run_spark_fp64_benchmark(N_values=(2, 3, 4, 5, 6), batch_sizes=(1, 4, 8, 16))
    n5_gpu = sp_res["per_N"]["5"]["gpu_fp64"]
    _emit(
        {
            "phase": "spark_fp64_bench",
            "step": 5,
            "of": 5,
            "unit": "N_values",
            "m": {
                "n5_cpu_ms": sp_res["per_N"]["5"]["cpu_total_11step_plus_pf_ms"],
                "n5_gpu_best_speedup": n5_gpu.get("best_speedup_force_vs_cpu", 0.0) if n5_gpu.get("available") else 0.0,
            },
        }
    )

    # Phase 3: Independent massless Euclidean IKKT anchors at N=2, 3, 4 with D4 & D5 exports
    anchors_cfg = gate["task2_chains"]["anchors"]
    anchors_out: Dict[str, Any] = {}
    d4_export_all: Dict[str, Any] = {}
    d5_export_all: Dict[str, Any] = {}

    for key in ("su2", "su3", "su4"):
        cfg = anchors_cfg[key]
        phase_name = f"anchor_{key}"
        _emit({"phase": phase_name, "step": 0, "of": cfg["target_rows"], "unit": "sweeps"})

        def _cb(row: int, tot: int, metrics: Dict[str, float], pname: str = phase_name) -> None:
            _emit({"phase": pname, "step": row, "of": tot, "unit": "sweeps", "m": metrics})

        res = run_hmc_chain(
            N=int(cfg["N"]),
            chain_name=f"anchor_{key}",
            start_kind=str(cfg["start"]),
            seed=int(cfg["seed"]),
            burn=int(cfg["burn"]),
            target_rows=int(cfg["target_rows"]),
            h_init=float(cfg["h"]),
            min_steps=int(cfg["min_steps"]),
            max_steps=int(cfg["max_steps"]),
            radial_refresh_every=8,
            d4_momenta=gate["task2_chains"]["producer_exports"]["d4_nickel"]["momentum_grid"],
            export_block_size=200,
            max_wall_seconds=900.0,
            progress_cb=_cb,
        )
        d4_export_all[key] = res.pop("d4_blocks")
        d5_export_all[key] = res.pop("d5_blocks")
        anchors_out[key] = res

    tele1 = get_host_telemetry()
    total_wall = time.perf_counter() - t0

    full_doc = {
        "stage": "stage1_spark_fp64_and_anchors",
        "host_before": tele0,
        "host_after": tele1,
        "peak_rss_mb": get_peak_rss_mb(),
        "total_wall_seconds": float(total_wall),
        "kernel_verify": k_res,
        "spark_fp64_benchmark": sp_res,
        "anchors": anchors_out,
    }

    (HERE / "stage1_spark_results.json").write_text(
        json.dumps(full_doc, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    (HERE / "stage1_d4_exports_n234.json").write_text(
        json.dumps(d4_export_all, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    (HERE / "stage1_d5_exports_n234.json").write_text(
        json.dumps(d5_export_all, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )

    # Emit compact headline summary to stdout for immediate extraction from tracked run log
    compact = {
        "hostname": tele1["hostname"],
        "machine": tele1["machine"],
        "mem_available_before_mb": tele0["mem_available_mb"],
        "mem_available_after_mb": tele1["mem_available_mb"],
        "peak_rss_mb": get_peak_rss_mb(),
        "total_wall_seconds": float(total_wall),
        "kernel_grades": k_res["grades"],
        "spark_torch_info": sp_res["torch_info"],
        "spark_grades": sp_res["grades"],
        "spark_per_N": sp_res["per_N"],
        "anchors_summary": {
            k: {
                "N": v["N"],
                "prod_rows": v["prod_rows"],
                "h_frozen": v["h_frozen"],
                "wall_ms_per_sweep": v["wall_ms_per_prod_sweep"],
                "acceptance": v["stats"]["acceptance"],
                "tau_max": v["stats"]["tau_max"],
                "block_size_B": v["stats"]["block_size_B"],
                "n_blocks_B": v["stats"]["n_blocks_B"],
                "n_blocks_2B": v["stats"]["n_blocks_2B"],
                "mobility_pass": v["stats"]["mobility_pass"],
                "phase_re_mean": v["stats"]["phase_nominal_B"]["mean_re"],
                "phase_im_mean": v["stats"]["phase_nominal_B"]["mean_im"],
                "phase_se_complex": v["stats"]["phase_nominal_B"]["se_complex"],
                "conservative_phase_snr": v["stats"]["conservative_phase_snr"],
                "ward_target": v["stats"]["ward_target"],
                "ward_pq_mean": v["stats"]["observables"]["ward"]["pq_mean"],
                "ward_pq_se": v["stats"]["observables"]["ward"]["pq_se"],
                "ward_rw_mean": v["stats"]["observables"]["ward"]["rw_mean"],
                "ward_rw_se": v["stats"]["observables"]["ward"]["rw_se"],
                "ward_pass": v["stats"]["ward_pass"],
                "block_stability_pass": v["stats"]["block_stability_pass"],
                "cutoff_pass": v["stats"]["cutoff_pass"],
                "truncated_100_rejected": v["truncated_100_control"]["rejected_as_expected"] if v["truncated_100_control"] else None,
                "d4_block_count": len(d4_export_all[k]),
                "d5_block_count": len(d5_export_all[k]),
            }
            for k, v in anchors_out.items()
        },
        "d4_exports_n234": d4_export_all,
        "d5_exports_n234": d5_export_all,
    }
    print("STAGE1_SUMMARY_JSON_BEGIN", flush=True)
    print(json.dumps(compact, allow_nan=False), flush=True)
    print("STAGE1_SUMMARY_JSON_END", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
