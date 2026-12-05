"""Deterministic reproduction and --check verification runner for X-A1-G2G3."""

from __future__ import annotations

import argparse
import hashlib
import os
import sys
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("ELAN_OFFLINE", "1")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
sys.dont_write_bytecode = True

LANE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(LANE_DIR))

import audit_a1_g2g3  # noqa: E402
import lean_verify  # noqa: E402
import make_figure  # noqa: E402
from verdict import dumps_json_strict, load_json_strict  # noqa: E402


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_check() -> None:
    stored_lean = load_json_strict(LANE_DIR / "lean_status.json")
    stored_results = load_json_strict(LANE_DIR / "results.json")
    stored_handoff = load_json_strict(LANE_DIR / "handoff.json")
    stored_tsv = (LANE_DIR / "findings.tsv").read_text(encoding="utf-8")

    # Freeze invariance check
    assert stored_results["design_gate_sha256"] == _sha256(LANE_DIR / "design_gate.json")
    assert stored_results["verdict_py_sha256"] == _sha256(LANE_DIR / "verdict.py")
    assert stored_handoff["design_gate_sha256"] == stored_results["design_gate_sha256"]
    assert stored_handoff["verdict_py_sha256"] == stored_results["verdict_py_sha256"]

    fresh_lean = lean_verify.verify_lean(write_status=False)
    assert fresh_lean == stored_lean, "lean_status.json mismatch on fresh verify_lean()"

    fresh_results, fresh_findings, fresh_handoff = audit_a1_g2g3.run_audit(write_outputs=False)
    # Compare deterministic core fields (excluding wall-clock timing if any)
    assert load_json_strict(dumps_json_strict(fresh_results)) == stored_results, "results.json mismatch"
    assert load_json_strict(dumps_json_strict(fresh_handoff)) == stored_handoff, "handoff.json mismatch"

    fresh_tsv_lines = ["id\tprobe\tgrade\tsummary"] + [
        f"{f['id']}\t{f['probe']}\t{f['grade']}\t{f['summary'].replace(chr(9), ' ').replace(chr(10), ' ')}"
        for f in fresh_findings
    ]
    assert "\n".join(fresh_tsv_lines) + "\n" == stored_tsv, "findings.tsv mismatch"

    assert (LANE_DIR / "figures" / "xa1_g2g3_audit.pdf").exists()
    assert (LANE_DIR / "figures" / "xa1_g2g3_audit.png").exists()
    print(
        f"REPRODUCE --check PASS: verdict={stored_handoff['verdict']}, "
        f"lean={stored_lean['theorem_count']} thms ({stored_lean['mutations_failed_as_expected']}/"
        f"{stored_lean['mutations_total']} mut), 0 mismatches."
    )


def run_rebuild() -> None:
    lean_verify.verify_lean(write_status=True)
    audit_a1_g2g3.run_audit(write_outputs=True)
    make_figure.generate_figure()
    run_check()


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce or verify X-A1-G2G3 audit artifacts.")
    ap.add_argument("--check", action="store_true", help="Verify committed outputs match fresh recomputation.")
    args = ap.parse_args()
    if args.check:
        run_check()
    else:
        run_rebuild()


if __name__ == "__main__":
    main()
