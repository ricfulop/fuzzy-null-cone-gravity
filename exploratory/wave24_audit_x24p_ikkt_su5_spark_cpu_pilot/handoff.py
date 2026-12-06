"""Build wave24_handoff.json from results/analysis.json, findings.tsv, the CPU ledger and the
Lean status.  Every serialized headline field is derived here, and test_x24p.py rebuilds the
handoff and requires an exact match, so an edited leaf fails the tests.

    python3 handoff.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")
CAP_CORE_S = 9000.0
STAGE_CAPS = {"stage1": 1260.0, "stage2": 1260.0, "stage3": 5400.0, "stage4": 1080.0}


def ledger_totals():
    rows = [json.loads(line) for line in (HERE / "results" / "cpu_ledger.jsonl").read_text().splitlines()]
    stage = dict.fromkeys(STAGE_CAPS, 0.0)
    runs = {}
    for r in rows:
        if r.get("kind") == "spark":
            stage[r["stage"]] += r["core_s"] + r.get("core_s_unattributed", 0.0)
            runs.setdefault(r["exp_run_id"], 0.0)
            runs[r["exp_run_id"]] = max(runs[r["exp_run_id"]], r.get("process_cpu_s", 0.0))
        elif r.get("kind") == "local":
            stage["stage4"] += r["core_s"]
    spark = sum(runs.values())
    total = spark + stage["stage4"]
    return {"rows": len(rows), "stage_core_s": stage, "spark_process_core_s": spark,
            "total_core_s": total, "total_core_h": total / 3600, "cap_core_s": CAP_CORE_S,
            "within_caps": total <= CAP_CORE_S and all(stage[k] <= STAGE_CAPS[k] for k in STAGE_CAPS),
            "paid_usd": sum(r.get("paid_usd", 0) for r in rows),
            "gpu_launched": any(r.get("gpu") for r in rows),
            "spark_runs": sorted(runs)}


def findings():
    with open(HERE / "findings.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tally = {s: sum(r["severity"] == s for r in rows) for s in SEVERITIES}
    return rows, tally


def build():
    a = json.loads((HERE / "results" / "analysis.json").read_text())
    lean = json.loads((HERE / "results" / "lean_status.json").read_text())
    rows, tally = findings()
    pc, pd, pe, pb, pa = a["probe_c"], a["probe_d"], a["probe_e"], a["probe_b"], a["probe_a"]
    st = pc["starts"]
    return {
        "audit": "X24P",
        "target": {"track": "24P", "commit": a["target_commit"], "freeze": "f608a02b83070f05fe43da5164cccd9bfc274d2a",
                   "claimed_verdict": "SU5-MARGINAL", "regrade_reducer_24p": a["regrade"]["reducer_24p"]},
        "verdict": a["verdict"],
        "grades": a["grades"],
        "severity_tally": tally,
        "findings": [{"id": r["id"], "severity": r["severity"]} for r in rows],
        "headline": {
            "pooled_phase_modulus_24p": pc["pooled_phase_modulus_doubled"],
            "independent_phase_modulus": pd.get("phase_modulus"),
            "independent_z_vs_24p": pd.get("z_vs_24p"),
            "independent_n_post": pd.get("n_post"),
            "independent_ward_4SB": (pd.get("ward") or {}).get("mean_4SB"),
            "independent_ward_z": (pd.get("ward") or {}).get("z"),
            "independent_node_flag_rate": pd.get("node_flag_rate"),
            "independent_c5_s_per_sweep": pd.get("c5"),
            "identity_numbers_compared": pc["identity"]["compared_numbers"],
            "identity_max_abs_diff": pc["identity"]["max_abs_number_diff"],
            "tail_minus_bulk_re_w": pc["c_assoc"]["pooled_tail_minus_bulk"],
            "tail_minus_bulk_z": pc["c_assoc"]["z"],
            "cut95_phase_shift": {s: st[s]["radial_cutoffs"][0]["rows"]["phase_modulus"]["shift"] for s in st},
            "cut95_robust_median_abs_z": {s: v["median_abs_z"] for s, v in pc["c_robust"]["starts"].items()},
            "pq_lambda2_class": pc["pq_lambda2"]["class"],
            "node_flag_rate_24p": {s: st[s]["node_flag_rate"] for s in st},
            "max_reversibility": pb.get("max_rev"),
            "dH_ratio_high_median": pb["dH_ratio_high"]["median"],
            "dH_ratio_high_fraction_in_band": pb["dH_ratio_high"]["fraction_in_1.5_10"],
            "dH_ratio_control_median": pb["dH_ratio_control"]["median"],
            "kernel_max_fixed_external": pa["max_fixed_external"],
            "kernel_chain_configs": pa["n_chain_configs"],
            "ledger_24p_core_s": pe["ledger_core_s"],
            "decay_rate_per_N2m1": pe["decay_rate_per_N2m1"],
            "F2_refit_N5": pe["fits"]["pooled"]["F2"]["pred"]["5"],
            "projection_su6_core_h": pe["projection"]["costs"]["6"]["core_h"],
            "projection_su8_core_h": pe["projection"]["costs"]["8"]["core_h"],
            "llr_su6_pilot_core_h": pe["projection"]["llr_su6_core_h"],
        },
        "budget": ledger_totals(),
        "lean": {k: lean[k] for k in ("theorems", "warnings", "sorry", "native_decide", "axioms", "live_mutations", "pass")},
        "scope": "Finite-N Euclidean massless SU(5) method audit; not large-N symmetry breaking, not Lorentzian time, "
                 "not dynamical (3+1)D emergence, not gravitational consistency. Radial Ward is a radial-sector check only.",
        "core_link": "Link 2 stays PARTIAL; Gate 4 stays OPEN.",
    }


def main():
    text = json.dumps(build(), indent=1, sort_keys=True, allow_nan=False) + "\n"
    (HERE / "wave24_handoff.json").write_text(text)
    print("wave24_handoff.json written")


if __name__ == "__main__":
    main()
