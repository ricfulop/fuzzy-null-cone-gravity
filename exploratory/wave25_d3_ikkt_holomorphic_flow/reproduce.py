"""Reproduce and audit Wave 25 Lane D3 handoff artifacts without re-running MCMC sweeps."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from verdict import compute_verdict

ROOT = Path(__file__).resolve().parent
FREEZE_V1_COMMIT = "65c8965281901b8717d660da21c066c5769c2f17"
FREEZE_V2_COMMIT = "9de877f86ef822b30c00a2bbfd3097156126fc90"


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_handoff() -> dict[str, object]:
    results = json.loads((ROOT / "results.json").read_text())
    lean = json.loads((ROOT / "lean_status.json").read_text())
    k_doc = json.loads((ROOT / "kernel_checks.json").read_text())
    s2_doc = json.loads((ROOT / "su2_control.json").read_text())
    s3_doc = json.loads((ROOT / "su3_reality_and_ref.json").read_text())
    s4_doc = json.loads((ROOT / "su4_flow.json").read_text())

    recomputed_verdict = compute_verdict(results["grades"])
    if recomputed_verdict != results["verdict"]:
        raise ValueError(f"Verdict mismatch: {results['verdict']} vs {recomputed_verdict}")

    artifacts = {}
    for fname in (
        "design_gate.json",
        "verdict.py",
        "IKKTHolomorphicFlow.lean",
        "lean_status.json",
        "kernel_checks.json",
        "su2_control.json",
        "su3_reality_and_ref.json",
        "su4_flow.json",
        "results.json",
    ):
        p = ROOT / fname
        if p.exists():
            artifacts[fname] = sha256_file(p)

    return {
        "schema_version": "wave25-d3-handoff-v1",
        "lane": "D3",
        "core_link": 2,
        "baseline_commit": "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca",
        "freeze_v1_commit": FREEZE_V1_COMMIT,
        "freeze_v2_commit": FREEZE_V2_COMMIT,
        "verdict": recomputed_verdict,
        "grades": results["grades"],
        "headlines": results["headlines"],
        "budget": results["budget"],
        "host": results["host"],
        "lean_summary": {
            "version": lean["version"],
            "theorems": lean["theorems"],
            "warnings": lean["warnings"],
            "sorry": lean["sorry"],
            "native_decide": lean["native_decide"],
            "axioms": lean["axioms"],
            "mutations_failed": sum(1 for m in lean["live_mutations"].values() if m["exit"] != 0),
        },
        "su3_real_subspace_obstruction": s3_doc["real_subspace_obstruction"],
        "su4_scaling": s4_doc["scaling"],
        "su4_pooled_by_T": s4_doc["pooled_by_T"],
        "su2_ward_checks": s2_doc["ward_checks"],
        "kernel_summary": {
            n: {
                "max_grad_rel": k_doc["per_N"][n]["max_grad_rel"],
                "max_hess_fd_rel": k_doc["per_N"][n]["max_hess_fd_rel"],
                "jac_fd_rel": k_doc["per_N"][n]["jac_fd_rel"],
                "flow_with_jac_cpu_sec": k_doc["per_N"][n]["flow_with_jac_cpu_sec"],
                "cost_ratio_flow_over_pq": k_doc["per_N"][n]["cost_ratio_flow_over_pq"],
            }
            for n in ("2", "3", "4")
        },
        "d4_t0_reference_exports": {
            "su3_pooled_C_p": s3_doc["t0_reference"]["d4_export"]["pooled_C_p"],
            "su4_pooled_C_p": s4_doc["t0_reference"]["d4_export"]["pooled_C_p"],
            "p_grid": s4_doc["t0_reference"]["d4_export"]["p_grid"],
            "scope": "real_hermitian_t0_reference_only",
        },
        "d5_t0_reference_exports": {
            "su3": s3_doc["t0_reference"]["d5_export"],
            "su4": s4_doc["t0_reference"]["d5_export"],
        },
        "artifact_sha256": artifacts,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="Verify existing handoff JSON matches recomputation.")
    args = parser.parse_args()

    handoff = build_handoff()
    out_path = ROOT / "wave25_d3_handoff.json"
    serialized = json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.check:
        if not out_path.exists():
            raise SystemExit("wave25_d3_handoff.json missing")
        existing = json.loads(out_path.read_text())
        if json.dumps(existing, sort_keys=True, allow_nan=False) != json.dumps(handoff, sort_keys=True, allow_nan=False):
            raise SystemExit("wave25_d3_handoff.json disagrees with recomputation")
        print("REPRODUCE CHECK PASS:", handoff["verdict"])
    else:
        out_path.write_text(serialized)
        print("Wrote wave25_d3_handoff.json:", handoff["verdict"])


if __name__ == "__main__":
    main()
