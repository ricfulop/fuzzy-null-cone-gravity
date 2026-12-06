"""Deterministic reproduction and check entry point for Wave 25 Lane D1-direct.

Usage:
  python3 -B reproduce.py --check   # Verify committed artifacts, Lean 4.36, and deterministic parity without overwriting timings
  python3 -B reproduce.py           # Re-run Task 1, N=2..6 cross-verify, Lean 4.36, figures, and handoff builders
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from build_handoff import build_handoff_and_results
from cross_verify_and_bench import run_cross_verify_and_scaling
from figures.make_figures import make_all_figures
from lean_verify import verify_lean
from verdict import reduce_all
from verify_kernel import run_task1_verification


def check_committed_artifacts() -> int:
    """Verify all committed JSON artifacts, verdict consistency, and Lean compilation."""
    required = [
        "design_gate.json",
        "task1_kernel_verify.json",
        "cross_verify_24i_n2_to_n6.json",
        "lean_status.json",
        "results.json",
        "wave25_handoff.json",
        "report.md",
        "figures/fig1_three_engine_parity.png",
        "figures/fig1_three_engine_parity.pdf",
        "figures/fig2_scaling_and_gb10_roofline.png",
        "figures/fig2_scaling_and_gb10_roofline.pdf",
    ]
    for rel in required:
        p = HERE / rel
        if not p.is_file():
            raise FileNotFoundError(f"Missing required deliverable: {rel}")

    res = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
    ho = json.loads((HERE / "wave25_handoff.json").read_text(encoding="utf-8"))
    reduced = reduce_all(ho["grades"])
    assert ho["su5_verdict"] == reduced["su5_verdict"] == res["computed_verdicts"]["su5_verdict"]
    assert ho["spark_verdict"] == reduced["spark_verdict"] == res["computed_verdicts"]["spark_verdict"]

    # Live Lean replay
    lean_live = verify_lean()
    assert lean_live["passed"] is True
    assert lean_live["theorem_count"] == ho["lean_certificate"]["theorem_count"] == 15
    assert lean_live["warnings"] == 0 and lean_live["sorry_count"] == 0
    assert lean_live["all_mutations_killed"] is True

    print(
        f"REPRODUCE --check PASS: su5_verdict={ho['su5_verdict']} "
        f"spark_verdict={ho['spark_verdict']} "
        f"cross_cert={ho['cross_family_kernel_certification']['status']} "
        f"lean={lean_live['theorem_count']} theorems (5/5 mutations killed)"
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Wave 25 D1-direct reproduction script")
    parser.add_argument("--check", action="store_true", help="Verify committed artifacts and live Lean replay")
    args = parser.parse_args()
    if args.check:
        return check_committed_artifacts()

    run_task1_verification()
    run_cross_verify_and_scaling()
    lean_res = verify_lean()
    if not lean_res["passed"]:
        raise RuntimeError("Lean verification failed")
    make_all_figures()
    build_handoff_and_results()
    return check_committed_artifacts()


if __name__ == "__main__":
    raise SystemExit(main())
