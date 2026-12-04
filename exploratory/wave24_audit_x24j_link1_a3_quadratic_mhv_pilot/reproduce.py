"""Regenerate independent evidence or verify the synchronized release."""
import argparse
from pathlib import Path
import subprocess
import sys

from audit_io import HERE, guarded, write

MIRROR = (Path.home()/".local/share/openresearch/files/scratch-db17dab4"
          /"wave24-audit-x24j-link1-a3-quadratic-mhv-pilot-2026-12-04")


def measure():
    from c5_audit import main as c5
    from lean_check import check
    from physics import channel_run, h10_run, r5_run, regularity_run
    from provenance import checks
    from replay_upstream import main as replay
    from verdict import handoff

    for name, function in (("channel", channel_run), ("h10", h10_run),
                           ("regularity", regularity_run), ("r5", r5_run)):
        write(f"{name}.json", guarded(name, function))
    replay()
    c5()
    write("lean_status.json", guarded("audit_lean", check))
    write("provenance.json", checks())
    write("wave24_handoff.json", handoff())


def verify(record):
    args = [sys.executable, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-W", "error", "-v"]
    return guarded("audit_pytest", lambda: subprocess.run(args, cwd=HERE, check=False, timeout=60).returncode,
                   record=record)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measure", action="store_true")
    parser.add_argument("--record-verification", action="store_true")
    options = parser.parse_args()
    if options.measure:
        measure()
        return 0
    return verify(options.record_verification)


if __name__ == "__main__":
    sys.exit(main())
