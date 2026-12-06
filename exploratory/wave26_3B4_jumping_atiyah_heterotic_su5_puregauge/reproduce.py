"""Replay numerical artifacts in a temporary directory for a byte comparison."""
import argparse
import json
from pathlib import Path
import tempfile

from audit import run
from figures import render
from verify_lean import render_certificate

ROOT = Path(__file__).resolve().parent
OUTPUTS = ("results.json", "summary.png", "summary.pdf", "Certificate.lean")


def generate(destination):
    result = run()
    (destination / "results.json").write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    (destination / "Certificate.lean").write_text(render_certificate())
    render(result, destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        with tempfile.TemporaryDirectory() as scratch:
            candidate = Path(scratch)
            generate(candidate)
            mismatches = [name for name in OUTPUTS
                          if (ROOT / name).read_bytes() != (candidate / name).read_bytes()]
            if mismatches:
                raise SystemExit("Different bytes in " + ", ".join(mismatches))
            print(f"{len(OUTPUTS)}/{len(OUTPUTS)} outputs match byte-for-byte")
    else:
        generate(ROOT)
