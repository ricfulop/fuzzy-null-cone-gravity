"""One-command reproduction entry point for Wave 25 X-E short-range gravity audit."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from audit_verify import HANDOFF_PATH, RESULTS_PATH, load_strict_json, run_audit
from lean_verify import STATUS_PATH, verify_lean
from make_figure import make_figures


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed artifacts match fresh replay")
    args = parser.parse_args()

    if args.check:
        prev_handoff = HANDOFF_PATH.read_bytes()
        prev_lean = STATUS_PATH.read_bytes()
        run_audit()
        verify_lean()
        if HANDOFF_PATH.read_bytes() != prev_handoff:
            raise SystemExit("audit_handoff.json drifted on replay")
        if STATUS_PATH.read_bytes() != prev_lean:
            raise SystemExit("lean_status.json drifted on replay")
        print("Replay check PASS: audit_handoff.json and lean_status.json byte-identical")
        return

    res = run_audit()
    lean = verify_lean()
    png, pdf = make_figures()
    print(
        f"Reproduced X25-E-SRG: verdict={res['verdict']}, "
        f"lean_theorems={lean['theorem_count']}, figures=({png.name}, {pdf.name})"
    )


if __name__ == "__main__":
    main()
