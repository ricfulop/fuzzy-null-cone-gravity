"""Reproducible entrypoint and byte-check verifier for X25-E-QCD audit."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

from audit_verify import (
    HANDOFF_PATH,
    SUMMARY_PATH,
    load_frozen_audit_gate,
    parse_strict_json,
    run_full_audit,
)
from make_figures import PDF_PATH, PNG_PATH, make_figure, verify_pdf_fonts


ROOT = Path(__file__).resolve().parent


def canonical_bytes(payload: Any) -> bytes:
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def check_outputs() -> dict[str, Any]:
    gate, gate_sha = load_frozen_audit_gate()
    if not SUMMARY_PATH.exists() or not HANDOFF_PATH.exists():
        raise FileNotFoundError("Missing audit_summary.json or wave25_handoff.json; run reproduce.py first")
    if not PNG_PATH.exists() or not PDF_PATH.exists():
        raise FileNotFoundError("Missing diagnostic figure PNG/PDF; run reproduce.py first")

    disk_summary = parse_strict_json(SUMMARY_PATH.read_bytes())
    disk_handoff = parse_strict_json(HANDOFF_PATH.read_bytes())

    fresh_summary, fresh_handoff = run_full_audit(run_lean_mutations=True)

    # Restore exact check comparison against what was on disk before recomputing
    if canonical_bytes(disk_summary) != canonical_bytes(fresh_summary):
        raise AssertionError("audit_summary.json on disk does not match deterministic replay")
    if canonical_bytes(disk_handoff) != canonical_bytes(fresh_handoff):
        raise AssertionError("wave25_handoff.json on disk does not match deterministic replay")

    summary_sha = hashlib.sha256(SUMMARY_PATH.read_bytes()).hexdigest()
    if disk_handoff["audit_gate_sha256"] != gate_sha:
        raise AssertionError("Handoff audit_gate_sha256 mismatch")
    if disk_handoff["audit_summary_sha256"] != summary_sha:
        raise AssertionError("Handoff audit_summary_sha256 mismatch")

    fonts = verify_pdf_fonts(PDF_PATH)
    return {
        "check": "PASS",
        "audit_id": gate["audit_id"],
        "verdict": disk_handoff["verdict"],
        "audit_gate_sha256": gate_sha,
        "audit_summary_sha256": summary_sha,
        "handoff_sha256": hashlib.sha256(HANDOFF_PATH.read_bytes()).hexdigest(),
        "pdf_fonts": fonts,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce or verify X25-E-QCD cross-family audit")
    parser.add_argument("--check", action="store_true", help="Verify on-disk outputs match deterministic replay")
    args = parser.parse_args()

    if args.check:
        res = check_outputs()
        print(json.dumps(res, indent=2, sort_keys=True, allow_nan=False))
        return 0

    summary, handoff = run_full_audit(run_lean_mutations=True)
    fig_info = make_figure(summary)
    print(
        json.dumps(
            {
                "status": "REPRODUCED",
                "verdict": handoff["verdict"],
                "counts": handoff["counts"],
                "figure": fig_info,
            },
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
