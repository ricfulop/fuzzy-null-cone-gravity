"""Deterministic entry point and byte-identical --check verifier for X25-B3-KS74-MIRROR."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

from audit_verify import HANDOFF_PATH, SUMMARY_PATH, load_frozen_audit_gate, parse_strict_json, run_audit
from make_figures import PDF_PATH, PNG_PATH, make_figure, verify_pdf_fonts

ROOT = Path(__file__).resolve().parent


def canonical_bytes(obj: dict) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce or verify X25-B3-KS74-MIRROR audit artifacts.")
    parser.add_argument("--check", action="store_true", help="Verify byte-identical deterministic reproduction.")
    args = parser.parse_args(argv)

    gate, gate_sha = load_frozen_audit_gate()

    if args.check:
        if not SUMMARY_PATH.exists() or not HANDOFF_PATH.exists():
            raise FileNotFoundError("Missing audit_summary.json or wave25_handoff.json before --check")
        prev_summary = SUMMARY_PATH.read_bytes()
        prev_handoff = HANDOFF_PATH.read_bytes()
        run_audit()
        new_summary = SUMMARY_PATH.read_bytes()
        new_handoff = HANDOFF_PATH.read_bytes()
        if new_summary != prev_summary:
            raise AssertionError("Non-deterministic audit_summary.json under --check")
        if new_handoff != prev_handoff:
            raise AssertionError("Non-deterministic wave25_handoff.json under --check")
        if not PNG_PATH.exists() or not PDF_PATH.exists():
            raise FileNotFoundError("Missing figure PNG or PDF")
        fonts = verify_pdf_fonts(PDF_PATH)
        handoff = parse_strict_json(new_handoff)
        print(
            json.dumps(
                {
                    "audit_gate_sha256": gate_sha,
                    "audit_id": gate["audit_id"],
                    "audit_summary_sha256": hashlib.sha256(new_summary).hexdigest(),
                    "check": "PASS",
                    "handoff_sha256": hashlib.sha256(new_handoff).hexdigest(),
                    "pdf_fonts": fonts,
                    "verdict": handoff["verdict"],
                },
                indent=2,
                sort_keys=True,
            )
        )
        return 0

    summary = run_audit()
    fig = make_figure()
    print(
        json.dumps(
            {
                "counts": summary["counts"],
                "figure": fig,
                "status": "REPRODUCED",
                "verdict": summary["verdict"],
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
