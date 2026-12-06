"""Deterministic reproduction and --check verification script for X-A3b-G0bPre."""

from __future__ import annotations

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

from audit_a3b_g0bpre import run_audit
from make_figure import build_figure

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent
FREEZE_COMMIT = "0e0a0d10b8da04dad4804c60755a881e4b5d129f"
FROZEN_FILES = ("design_gate.json", "verdict.py")
CHECKED_OUTPUTS = ("lean_status.json", "results.json", "handoff.json", "findings.tsv")


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_freeze_immutability() -> list[str]:
    errors: list[str] = []
    for name in FROZEN_FILES:
        rel = f"exploratory/wave25_XA3b_g0bpre_beta_wff_audit/{name}"
        proc = subprocess.run(
            ["git", "show", f"{FREEZE_COMMIT}:{rel}"],
            cwd=REPO_ROOT,
            capture_output=True,
            check=False,
        )
        if proc.returncode != 0:
            errors.append(f"Unable to read frozen {name} at {FREEZE_COMMIT}")
            continue
        live = (HERE / name).read_bytes()
        if proc.stdout != live:
            errors.append(
                f"Frozen file {name} modified since Task 0 freeze {FREEZE_COMMIT}: "
                f"frozen={_sha256(proc.stdout)[:12]} live={_sha256(live)[:12]}"
            )
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description="Reproduce or --check X-A3b-G0bPre audit artifacts.")
    parser.add_argument("--check", action="store_true", help="Verify byte-identical regeneration of committed outputs.")
    args = parser.parse_args()

    freeze_errs = verify_freeze_immutability()
    if freeze_errs:
        for e in freeze_errs:
            print(f"FREEZE_ERROR: {e}", file=sys.stderr)
        return 1

    before: dict[str, bytes] = {}
    if args.check:
        for name in CHECKED_OUTPUTS:
            p = HERE / name
            if not p.exists():
                print(f"MISSING_COMMITTED_FILE: {name}", file=sys.stderr)
                return 1
            before[name] = p.read_bytes()

    results, handoff, _ = run_audit()
    pdf_path, png_path = build_figure(results)

    if args.check:
        mismatches = []
        for name in CHECKED_OUTPUTS:
            after = (HERE / name).read_bytes()
            if after != before[name]:
                mismatches.append(
                    f"{name}: before={_sha256(before[name])[:12]} after={_sha256(after)[:12]}"
                )
        if mismatches:
            print(f"REPRODUCE_CHECK_FAIL: {len(mismatches)} mismatch(es):", file=sys.stderr)
            for m in mismatches:
                print(f"  - {m}", file=sys.stderr)
            return 1
        print(
            f"REPRODUCE_CHECK_PASS: 0 mismatches across {len(CHECKED_OUTPUTS)} artifacts "
            f"(verdict={handoff['verdict']}, freeze={FREEZE_COMMIT[:8]} intact, "
            f"figure={pdf_path.name}/{png_path.name})"
        )
        return 0

    print(
        f"REPRODUCE_DONE: verdict={handoff['verdict']} counts={handoff['counts']} "
        f"figure={pdf_path.name}/{png_path.name}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
