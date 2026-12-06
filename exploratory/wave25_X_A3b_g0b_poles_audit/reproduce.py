#!/usr/bin/env python3
"""Deterministic reproduction & byte-identity verifier for X25-A3B-G0B-POLES."""
from __future__ import annotations

import argparse
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_verify as AV  # noqa: E402

RESULTS_PATH = HERE / "results" / "audit_results.json"
HANDOFF_PATH = HERE / "handoff.json"


def check_outputs() -> int:
    results, handoff = AV.run_full_audit()
    res_bytes = AV.canonical_json_bytes(results)
    han_bytes = AV.canonical_json_bytes(handoff)

    mismatches = []
    if not RESULTS_PATH.is_file() or RESULTS_PATH.read_bytes() != res_bytes:
        mismatches.append(str(RESULTS_PATH.relative_to(HERE)))
    if not HANDOFF_PATH.is_file() or HANDOFF_PATH.read_bytes() != han_bytes:
        mismatches.append(str(HANDOFF_PATH.relative_to(HERE)))

    if mismatches:
        print(f"REPRODUCE_CHECK_MISMATCH: {mismatches}", file=sys.stderr)
        return 1
    print(
        f"REPRODUCE_CHECK_BYTE_IDENTICAL: verdict={handoff['verdict']} "
        f"results={AV.sha256_bytes(res_bytes)[:16]} handoff={AV.sha256_bytes(han_bytes)[:16]}"
    )
    return 0


def write_outputs() -> int:
    AV.main()
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Reproduce or check X25-A3B-G0B-POLES outputs.")
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--check", action="store_true", help="Verify byte-identity without overwriting.")
    grp.add_argument("--write", action="store_true", help="Regenerate committed JSON outputs.")
    args = ap.parse_args(argv)
    return check_outputs() if args.check else write_outputs()


if __name__ == "__main__":
    raise SystemExit(main())
